#!/usr/bin/env python3
"""General-purpose posterior species-collapse plotting for BEAST/SPEEDEMON.

Python >=3.9; pip install matplotlib
Example:
  python plot_collapsed_species_general.py run.trees --epsilon 0.001 --burnin 10 -o result
Input: rooted ultrametric NEXUS tree logs (with or without Translate), or
semicolon-terminated Newick trees; gzip supported. Multiple independent runs may
be supplied; burn-in is removed separately from each run before pooling.
All posterior probabilities are marginal frequencies across retained trees.
Internal nodes use original descendant taxon sets; collapsed tips use exact
species clusters. Branch lengths in the plot are schematic.
"""
import argparse
import collections
import csv
import gzip
import json
import math
import re
import sys
from pathlib import Path
from dataclasses import dataclass

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams.update({"pdf.fonttype": 42, "svg.fonttype": "none"})
from matplotlib.patches import Polygon, Patch

# ---------- Input and Newick parsing ----------
def open_text(path):
    return gzip.open(path, "rt", encoding="utf-8-sig") if str(path).lower().endswith(".gz") else open(path, encoding="utf-8-sig")

def statements(path):
    """Stream semicolon-terminated statements, respecting quotes/comments."""
    buf = []
    quote = None
    brackets = 0
    with open_text(path) as handle:
        for line in handle:
            i = 0
            while i < len(line):
                c = line[i]
                buf.append(c)
                if quote:
                    if c == quote:
                        if i+1 < len(line) and line[i+1] == quote:
                            i += 1
                            buf.append(line[i])
                        else:
                            quote = None
                elif c == "[":
                    brackets += 1
                elif brackets:
                    if c == "]": brackets -= 1
                elif c in "'\"":
                    quote = c
                elif c == ";":
                    yield "".join(buf[:-1]).strip()
                    buf.clear()
                i += 1
    if without_comments("".join(buf)).strip():
        raise ValueError(f"{path}: incomplete final statement (missing ';' or unclosed quote/comment)")

def without_comments(s):
    out = []
    depth, quote, i = 0, None, 0
    while i < len(s):
        c = s[i]
        if depth:
            if c == "[": depth += 1
            elif c == "]": depth -= 1
        elif quote:
            out.append(c)
            if c == quote:
                if i+1 < len(s) and s[i+1] == quote:
                    i += 1
                    out.append(s[i])
                else: quote = None
        elif c == "[": depth += 1
        else:
            out.append(c)
            if c in "'\"": quote = c
        i += 1
    if depth or quote: raise ValueError("Unclosed comment or quoted label")
    return "".join(out)

TOKEN = re.compile(r"""'(?:''|[^'])*'|"(?:""|[^"])*"|[(),:;=]|[^\s(),:;='"]+""")
def unquote(s):
    return s[1:-1].replace(s[0]*2, s[0]) if len(s)>=2 and s[0] in "'\"" and s[-1]==s[0] else s

def translate_map(s):
    toks = TOKEN.findall(s)
    trans = {}
    i = 0
    while i < len(toks):
        if i+1 >= len(toks): raise ValueError("Malformed Translate block")
        key, name = map(unquote, toks[i:i+2])
        if key in trans or name in trans.values(): raise ValueError("Duplicate Translate ID or taxon")
        trans[key] = name
        i += 2
        if i < len(toks):
            if toks[i] != ",": raise ValueError("Expected comma in Translate block")
            i += 1
    return trans

def iter_trees(path):
    trans = {}
    in_trees = False
    for raw in statements(path):
        # Preserve [&U] for explicit unrooted-tree rejection.
        s = without_comments(raw).strip()
        s = re.sub(r"^#NEXUS\b", "", s, flags=re.I).strip()
        if re.match(r"^begin\s+trees\s*$",s,re.I):
            in_trees = True
            trans = {}
        elif re.match(r"^end(?:block)?\s*$",s,re.I):
            in_trees = False
        elif in_trees and re.match(r"^translate\b",s,re.I):
            trans = translate_map(re.sub(r"^translate\b", "", s, flags=re.I).strip())
        elif in_trees and re.match(r"^(?:tree|utree)\b",s,re.I):
            if re.match(r"^utree\b",s,re.I) or re.search(r"=\s*\[\s*&U\s*\]",raw,re.I):
                raise ValueError(f"{path}: explicitly unrooted tree")
            match = re.match(r"^tree\s+.*?=\s*(.*)$",s,re.I|re.S)
            if not match: raise ValueError(f"{path}: malformed tree statement")
            yield match.group(1), trans.copy()
        elif s.startswith("("):
            if re.match(r"^\s*\[\s*&U\s*\]",raw,re.I):
                raise ValueError(f"{path}: explicitly unrooted Newick tree")
            yield s, {}
        elif not s:
            continue

@dataclass
class RawNode:
    label: str = ""
    children: tuple = ()
    length: object = None

def read_newick(s, trans):
    toks = TOKEN.findall(s)
    i = 0
    def peek(): return toks[i] if i < len(toks) else None
    def parse():
        nonlocal i
        token = peek()
        if token is None: raise ValueError("Unexpected end of Newick")
        if token == "(":
            i += 1
            ch = [parse()]
            while peek() == ",":
                i += 1
                ch.append(parse())
            if peek() != ")": raise ValueError("Missing closing parenthesis")
            i += 1
            if len(ch)<2: raise ValueError("Unary internal node is unsupported")
            node = RawNode(children=tuple(ch))
            if peek() not in (None,",",")",":",";"):
                i += 1  # optional internal node name/support
        else:
            if token in (",",")",":",";","="): raise ValueError(f"Invalid tip label {token!r}")
            i += 1
            name = unquote(token)
            if trans and name not in trans: raise ValueError(f"Unknown Translate ID {name!r}")
            node = RawNode(label=trans.get(name,name))
        if peek() == ":":
            i += 1
            value = peek()
            if value is None: raise ValueError("Missing branch length")
            node.length = float(value)
            if not math.isfinite(node.length) or node.length < 0:
                raise ValueError("Branch lengths must be finite and nonnegative")
            i += 1
        return node
    root = parse()
    if i != len(toks): raise ValueError(f"Unexpected trailing token: {toks[i]!r}")
    return root

# ---------- Collapse and statistics ----------
# Topologies are nested immutable tuples. Leaf: ("L", (taxon,...)).
# Internal: ("I", (child,...)). Sorting child tuples ignores rotation.
def is_leaf(t): return t[0]=="L"
def tip_groups(t):
    return [t[1]] if is_leaf(t) else [g for c in t[1] for g in tip_groups(c)]
def all_members(t): return tuple(sorted(x for g in tip_groups(t) for x in g))
def topology_depth(t): return 0 if is_leaf(t) else 1+max(map(topology_depth,t[1]))

def collapse(root, epsilon, tol):
    clades = set()
    def visit(node, root=False):
        if not root and node.length is None: raise ValueError("Missing non-root branch length")
        if not node.children: return ("L",(node.label,)), 0., (node.label,)
        sub = [visit(ch) for ch in node.children]
        heights = [h+ch.length for (_,h,_),ch in zip(sub,node.children)]
        h = max(heights)
        if h-min(heights) > max(tol*max(abs(h),1e-12),1e-12):
            raise ValueError(f"Tree is not ultrametric (height difference {h-min(heights):g})")
        taxa = tuple(sorted(x for _,_,members in sub for x in members))
        clades.add(taxa)
        topo = ("L",taxa) if h < epsilon else ("I",tuple(sorted(t for t,_,_ in sub)))
        return topo,h,taxa
    topo,_,taxa = visit(root,True)
    if len(set(taxa)) != len(taxa): raise ValueError("Duplicate taxon labels in a tree")
    return topo,tuple(sorted(tip_groups(topo))),clades,taxa

def quote_newick(label):
    return "'" + label.replace("'","''") + "'" if re.search(r"[\s,():;\[\]'=]",label) else label
def serialize(t):
    return quote_newick(" + ".join(t[1])) if is_leaf(t) else "("+",".join(map(serialize,t[1]))+")"

def choose(topologies, partitions, top_n, mode):
    if mode=="topology":
        return [(len(g),partitions[g],ct,t,g) for (t,g),ct in topologies.most_common(top_n)]
    result=[]
    for g,pc in partitions.most_common(top_n):
        (t,_),ct=max(((k,v) for k,v in topologies.items() if k[1]==g),key=lambda item:item[1])
        result.append((len(g),pc,ct,t,g))
    return result

def rotate(t,rank):
    if is_leaf(t):
        return ("L",tuple(sorted(t[1],key=lambda x:(rank.get(x,math.inf),x))))
    children=tuple(rotate(c,rank) for c in t[1])
    return ("I",tuple(sorted(children,key=lambda c:(min(rank.get(x,math.inf) for x in all_members(c)),all_members(c)))))

def collect(args):
    topologies=collections.Counter()
    partitions=collections.Counter()
    clusters=collections.Counter()
    clades=collections.Counter()
    reports=[]
    taxa_ref=None
    N=0
    for path in args.trees:
        total=sum(1 for _ in iter_trees(path))
        if total==0: raise ValueError(f"{path}: no trees found")
        discarded=int(total*args.burnin/100)
        n_run=0
        read_count=0
        for i,(s,trans) in enumerate(iter_trees(path),1):
            read_count=i
            if i<=discarded: continue
            try:
                t,g,c,taxa=collapse(read_newick(s,trans),args.epsilon,args.ultrametric_tol)
                if taxa_ref is None: taxa_ref=taxa
                if taxa != taxa_ref: raise ValueError("Taxon set differs from other retained trees")
            except (ValueError,IndexError,TypeError) as exc:
                raise ValueError(f"{path}, tree {i}: {exc}") from exc
            topologies[(t,g)]+=1
            partitions[g]+=1
            clusters.update(g)
            clades.update(c)
            n_run+=1
        if read_count!=total: raise ValueError(f"{path} changed while reading; use a stable copy.")
        N+=n_run
        reports.append((str(path),total,discarded,n_run))
        print(f"{path}: {total} trees; discarded {discarded}; retained {n_run}")
    if not N: raise ValueError("No retained trees")
    return topologies,partitions,clusters,clades,reports,taxa_ref,N

def write_outputs(args,topologies,partitions,clusters,clades,reports,N,chosen):
    prefix=args.output
    def tsv(suffix,header,rows):
        with open(prefix+suffix,"w",newline="",encoding="utf-8") as f:
            w=csv.writer(f,delimiter="\t",lineterminator="\n",quoting=csv.QUOTE_MINIMAL)
            if header: w.writerow(header)
            w.writerows(rows)
    tsv("_runs.tsv",["input","trees","discarded","retained"],reports)
    tsv("_partitions.tsv",["species_count","count","posterior","clusters_json"],
        ((len(g),c,f"{c/N:.8f}",json.dumps(g,ensure_ascii=False)) for g,c in partitions.most_common()))
    # These topology files keep the familiar three-column layout.
    # Write explicitly rather than CSV quoting Newick containing double quotes.
    for suffix,rows in (
        ("_topologies.tsv",((tc,n,t) for n,pc,tc,t,g in chosen)),
        ("_all_topologies.tsv",((c,len(g),t) for (t,g),c in topologies.most_common()))):
        with open(prefix+suffix,"w",encoding="utf-8") as f:
            for c,n,t in rows: f.write(f"{100*c/N:.2f}%\t{n}\t{serialize(t)};\n")
    support=[]
    def walk(t,panel,n):
        taxa=all_members(t)
        if is_leaf(t):
            if len(taxa)>1:
                count=clusters[taxa]
                support.append((panel,n,"exact species cluster",count,N,f"{count/N:.8f}",json.dumps(taxa,ensure_ascii=False)))
        else:
            for child in t[1]:
                if not is_leaf(child):
                    taxa=all_members(child)
                    count=clades[taxa]
                    support.append((panel,n,"clade",count,N,f"{count/N:.8f}",json.dumps(taxa,ensure_ascii=False)))
                walk(child,panel,n)
    for panel,(n,pc,tc,t,g) in enumerate(chosen,1): walk(t,panel,n)
    tsv("_support.tsv",["panel","species_count","support_type","count","retained_trees","posterior","taxa_json"],support)

# ---------- Plotting ----------
def plot(args,chosen,clusters,clades,N):
    # Each path uniquely identifies a node, even in a one-species tree.
    def label_group(group):
        names=[x if args.keep_underscores else x.replace("_"," ") for x in group]
        if args.label_mode=="count" and len(names)>1:
            return f"{names[0]} (+{len(names)-1} taxa)"
        return "\n+ ".join(names)
    def layout(t,depth):
        positions={}
        y=0.0
        def visit(node,path):
            nonlocal y
            x=depth-topology_depth(node)
            if is_leaf(node):
                nlines=label_group(node[1]).count("\n")+1
                span=max(1.,.48*nlines+.20)
                cy=y+span/2
                y+=span
            else:
                children=[visit(c,path+(i,)) for i,c in enumerate(node[1])]
                cy=(children[0]+children[-1])/2
            positions[path]=(x,cy)
            return cy
        visit(t,())
        return positions,y
    cols=min(args.cols,len(chosen))
    rows=math.ceil(len(chosen)/cols)
    md=max(topology_depth(r[3]) for r in chosen)
    panel_layout=[layout(r[3],md) for r in chosen]
    row_heights=[max(panel_layout[i][1] for i in range(r*cols,min((r+1)*cols,len(chosen)))) for r in range(rows)]
    longest=max(len(line) for r in chosen for g in tip_groups(r[3]) for line in label_group(g).splitlines())
    # A larger tree gets a larger drawing area, not smaller labels.
    panel_w=max(7.0,0.64*md+0.075*longest+2.1)*args.font_size/10
    panel_h=[max(3.0,0.43*rh+1.25)*args.font_size/10 for rh in row_heights]
    figw=args.width or panel_w*cols
    figh=args.height or sum(panel_h)+1.4
    fig,axes=plt.subplots(rows,cols,figsize=(figw,figh),squeeze=False,
                          gridspec_kw={"height_ratios":panel_h})
    # Keep a shared schematic x-scale across panels.
    tree_width=max(1,md)
    label_units=max(5,tree_width*.08*longest/max(1,md)+longest*.12)
    def format_pp(c):
        return f"{c/N:.{args.decimals}f}" if args.support_format=="decimal" else f"{100*c/N:.{args.decimals}f}%"
    for idx,((n,pc,tc,t,g),(pos,ys)) in enumerate(zip(chosen,panel_layout)):
        ax=axes.flat[idx]
        def draw(node,path):
            x,y=pos[path]
            if not is_leaf(node):
                childpos=[pos[path+(i,)] for i in range(len(node[1]))]
                ax.plot([x,x],[childpos[0][1],childpos[-1][1]],c=args.branch_color,lw=args.linewidth)
                for i,c in enumerate(node[1]):
                    cp=path+(i,)
                    cx,cy=pos[cp]
                    tx=cx-.36 if is_leaf(c) and len(c[1])>1 else cx
                    ax.plot([x,tx],[cy,cy],c=args.branch_color,lw=args.linewidth)
                    if not is_leaf(c) and not args.hide_node_pp:
                        ax.text((x+tx)/2,cy-.10,format_pp(clades[all_members(c)]),
                                ha="center",va="bottom",fontsize=args.font_size*.80,color=args.branch_color)
                    draw(c,cp)
            else:
                group=node[1]
                key=tuple(sorted(group))
                merged=len(group)>1
                color=(args.consistent_color if clusters[key]==N else args.alternative_color) if merged else args.branch_color
                if merged:
                    ax.add_patch(Polygon([(x-.36,y),(x+.12,y-.28),(x+.12,y+.28)],closed=True,facecolor=color,edgecolor=color))
                    if not args.hide_cluster_pp:
                        ax.text(x-.10,y-.31,format_pp(clusters[key]),ha="center",va="bottom",
                                fontsize=args.font_size*.82,color=color,fontweight="bold")
                ax.text(md+.28,y,label_group(group),fontsize=args.font_size,
                        va="center",ha="left",fontstyle="italic" if args.italic else "normal",color=color,linespacing=1.05)
        x,y=pos[()]
        ax.plot([x-.45,x],[y,y],color=args.branch_color,lw=args.linewidth)
        draw(t,())
        ax.set_xlim(-.6,md+label_units)
        ax.set_ylim(row_heights[idx//cols]+.2,-.3)
        ax.axis("off")
        ax.set_title(f"{n} species | delimitation {pc/N:.2%}\nRepresentative topology: {tc/N:.2%} ({tc}/{N} trees)",
                     fontsize=args.font_size*1.18,fontweight="bold",loc="left",pad=10)
    for ax in axes.flat[len(chosen):]: ax.axis("off")
    if not args.no_title:
        fig.suptitle(args.title,fontsize=args.font_size*1.65,fontweight="bold",y=.98)
        fig.text(.5,1-.53/figh,f"SPEEDEMON | ε = {args.epsilon:g} | {args.burnin:g}% burn-in | {N} retained trees",
                 ha="center",fontsize=args.font_size,color="#475569")
    if not args.no_legend:
        fig.legend(handles=[Patch(color=args.consistent_color,label=args.consistent_label),
                            Patch(color=args.alternative_color,label=args.alternative_label)],
                   loc="lower center",bbox_to_anchor=(.5,.01),ncol=2,frameon=False,fontsize=args.font_size)
    fig.tight_layout(rect=(.01,.55/figh if not args.no_legend else .01,.99,1-(1.0 if not args.no_title else .1)/figh),w_pad=1.5,h_pad=1.8)
    for fmt in args.formats:
        dst=args.output+"."+fmt
        fig.savefig(dst,dpi=args.dpi,bbox_inches="tight",facecolor="white")
        print("Wrote",dst)
    plt.close(fig)

def main():
    ap=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    ap.add_argument("trees",nargs="+",help="One or more independent posterior tree files")
    ap.add_argument("--epsilon",required=True,type=float,help="Original SPEEDEMON collapse threshold")
    ap.add_argument("--burnin",type=float,default=10,help="Burn-in percent per input file")
    ap.add_argument("--top",type=int,default=2,help="Number of distinct results to show")
    ap.add_argument("--select",choices=["partition","topology"],default="partition",help="Rank species partitions or full topologies")
    ap.add_argument("--cols",type=int,default=2)
    ap.add_argument("-o","--output",default="collapsed_species_PP",help="Output prefix")
    ap.add_argument("--formats",nargs="+",choices=["png","svg","pdf"],default=["png","svg","pdf"])
    ap.add_argument("--dpi",type=int,default=300)
    ap.add_argument("--font-size",type=float,default=10.5)
    ap.add_argument("--linewidth",type=float,default=1.4)
    ap.add_argument("--width",type=float,help="Figure width in inches (auto by default)")
    ap.add_argument("--height",type=float,help="Figure height in inches (auto by default)")
    ap.add_argument("--decimals",type=int,default=2)
    ap.add_argument("--support-format",choices=["decimal","percent"],default="decimal")
    ap.add_argument("--label-mode",choices=["full","count"],default="full",help="Full merged names or compact first name + count")
    ap.add_argument("--keep-underscores",action="store_true")
    ap.add_argument("--no-italic",dest="italic",action="store_false",default=True)
    ap.add_argument("--title",default="Collapsed species trees with posterior support")
    ap.add_argument("--no-title",action="store_true")
    ap.add_argument("--no-legend",action="store_true")
    ap.add_argument("--hide-node-pp",action="store_true")
    ap.add_argument("--hide-cluster-pp",action="store_true")
    ap.add_argument("--consistent-label",default="Accurate cluster")
    ap.add_argument("--alternative-label",default="Alternative cluster")
    ap.add_argument("--consistent-color",default="#16836b")
    ap.add_argument("--alternative-color",default="#c56a15")
    ap.add_argument("--branch-color",default="#394759")
    ap.add_argument("--tip-order",help="Optional file with one original taxon name per line; otherwise auto order")
    ap.add_argument("--ultrametric-tol",type=float,default=1e-6,help="Relative tolerance for contemporaneous tip heights")
    args=ap.parse_args()
    if not math.isfinite(args.epsilon) or args.epsilon<=0 or not 0<=args.burnin<100 or min(args.top,args.cols,args.dpi)<1 or not 0<=args.decimals<=8:
        ap.error("Invalid epsilon, burn-in, top, cols, dpi, or decimals")
    for val in (args.font_size,args.linewidth,args.ultrametric_tol,args.width,args.height):
        if val is not None and (not math.isfinite(val) or val<=0): ap.error("Sizes and tolerance must be positive")
    Path(args.output).parent.mkdir(parents=True,exist_ok=True)
    top,parts,clusters,clades,reports,taxa,N=collect(args)
    selected=choose(top,parts,args.top,args.select)
    # Anchor other panels to the most probable representative, independent of taxon names.
    if args.tip_order:
        order=[x.strip() for x in Path(args.tip_order).read_text(encoding="utf-8-sig").splitlines() if x.strip()]
        if len(set(order))!=len(order) or not set(order).issubset(taxa): ap.error("Invalid tip-order file")
        order += [x for x in taxa if x not in set(order)]
    else:
        order=[x for g in tip_groups(selected[0][3]) for x in g]
    rank={t:i for i,t in enumerate(order)}
    chosen=[(n,pc,tc,rotate(t,rank),g) for n,pc,tc,t,g in selected]
    print(f"{N} retained trees; {len(taxa)} original taxa; {len(parts)} partitions; {len(top)} topologies")
    for n,pc,tc,_,_ in chosen: print(f"{n} species: partition {pc/N:.2%}, topology {tc/N:.2%}")
    write_outputs(args,top,parts,clusters,clades,reports,N,chosen)
    plot(args,chosen,clusters,clades,N)

if __name__=="__main__":
    try: main()
    except (ValueError,OSError) as e:
        sys.exit(f"Error: {e}")
