#!/usr/bin/env python3
"""Fresh consolidated figures for Geminiviridae PRISMA manuscript.

Source data: 13_tables_01_to_07_geminiviridae.xlsx (T1-T7, run 2026-12-16)
plus labelled aggregate values transcribed from the v2 figures where the
underlying record level CSV files were not present in the workspace
(genus complete-like/ICTV shares, top country/host lists, flow subset
marginals, country host breadth labels, component length totals, era
totals, Korea top lists). No unlabelled series (annual counts, length
histogram bins, flow link widths, era segments, Korea yearly counts) is
redrawn, because those values cannot be recovered exactly from the
available files. Satellites are never counted as Geminiviridae species.
World maps: Natural Earth 110m country boundaries
(consolidated_figures/ne_110m_admin_0_countries.geojson); only countries
with an available count (top 20 sample, top 15 submitter) are coloured.
"""
import json, math
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, PathPatch, Rectangle
from matplotlib.path import Path as MplPath
import matplotlib.patheffects as pe
import numpy as np

BASE = Path(__file__).resolve().parent
OUT = BASE / "consolidated_figures"; OUT.mkdir(exist_ok=True)
BLUE, ORANGE, TEAL, PURPLE, RED, GREY, DARK = "#2563eb", "#d97706", "#0f766e", "#7c3aed", "#dc2626", "#64748b", "#1e293b"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "axes.titlesize": 12,
                     "axes.labelsize": 10.5, "xtick.labelsize": 9.5, "ytick.labelsize": 9.5,
                     "axes.spines.top": False, "axes.spines.right": False})

def it(s):  # italic scientific name; spp. stays roman
    if s.endswith(" spp."):
        return r"$\it{" + s[:-5].replace(" ", r"\ ") + r"}$ spp."
    return r"$\it{" + s.replace(" ", r"\ ") + r"}$"

def panel(ax, letter, title):
    ax.set_title(f"{letter}. {title}", loc="left", fontweight="bold", fontsize=12.5, pad=8)

def hbar(ax, labels, vals, colors, xlabel, fmt="{:,.0f}", xmax=None, italic=False):
    y = np.arange(len(labels))[::-1]
    ax.barh(y, vals, color=colors, height=0.62)
    ax.set_yticks(y); ax.set_yticklabels([it(l) if italic else l for l in labels])
    ax.set_xlabel(xlabel); ax.grid(axis="x", ls="--", alpha=0.35); ax.set_axisbelow(True)
    if xmax: ax.set_xlim(0, xmax)
    for yi, v in zip(y, vals):
        ax.text(v, yi, " " + fmt.format(v), va="center", fontsize=9, fontweight="bold")

def save(fig, name):
    fig.savefig(OUT / name, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig); print(name)

# ---------------- verified source values ----------------
STRATA = [("Partial or subgenomic fragment", 9544, BLUE), ("Complete-like monopartite genome", 9205, BLUE),
          ("Complete-like DNA-A component", 7572, TEAL), ("Complete-like satellite component", 5978, ORANGE),
          ("Complete-like DNA-B component", 3681, PURPLE), ("Partial DNA-A component", 1831, TEAL),
          ("Partial satellite component", 348, ORANGE), ("Partial DNA-B component", 327, PURPLE),
          ("Long outlier (>3,500 nt)", 97, RED), ("Long satellite outlier", 5, RED)]
EXCL = [("Length below minimum", 398), ("Patent sequence", 280), ("Duplicate accession version", 4),
        ("Cloning or expression vector", 3), ("Outside target taxonomy", 2)]
META = [("Submitter country derived", 37338, 96.8), ("Genus assigned", 36879, 95.6),
        ("Sample country", 36686, 95.1), ("Plant host standardised", 34882, 90.4),
        ("ICTV binomial assigned", 33000, 85.5), ("Analysis year", 31061, 80.5)]
GENERA = [  # name, n, satellite?, complete-like %, ICTV %
 ("Begomovirus",26803,0,62.1,91.1),("Betasatellite",3253,1,91.0,79.6),("Mastrevirus",3029,0,84.2,97.6),
 ("Colecusatellite",909,1,96.8,52.7),("Grablovirus",449,0,58.1,98.4),("Curtovirus",407,0,44.7,81.1),
 ("Ageyesisatellite",386,1,99.7,100.0),("Capulavirus",272,0,73.9,99.6),
 ("Other Geminiviridae genera",225,0,97.3,95.1),("Other satellite genera",218,1,82.6,58.7),
 ("Deltasatellite",217,1,97.7,60.8),("Clecrusatellite",148,1,83.8,98.7),("Becurtovirus",143,0,62.9,64.3),
 ("Citlodavirus",140,0,0.0,94.3),("Oleurovirus",113,0,16.8,100.0),("Maldovirus",87,0,58.6,97.7),
 ("Gosmusatellite",80,1,87.5,97.5)]
SPECIES = [("Begomovirus coheni",3294,1666),("Begomovirus solanumdelhiense",2559,1009),
 ("Begomovirus manihotis",1352,414),("Mastrevirus storeyi",1198,1046),
 ("Begomovirus vignaradiataindiaense",789,232),("Betasatellite gossypimultanense",787,0),
 ("Begomovirus manihotisafricaense",702,253),("Begomovirus chillicapsici",670,492),
 ("Chilli leaf curl Pakistan alphasatellite",526,0),("Begomovirus ipomoeae",510,298),
 ("Begomovirus stanleyi",476,190),("Begomovirus gossypimultanense",470,254),
 ("Mastrevirus hordei",449,334),("Begomovirus solanumseverugosi",405,286),
 ("Begomovirus cucurbitapeponis",405,226)]
SAMPLE20 = [("India",6795),("Pakistan",5202),("China",4013),("Brazil",2638),("United States",1532),
 ("Mexico",963),("Spain",848),("Iran",812),("Indonesia",611),("Burkina Faso",516),("Kenya",491),
 ("Madagascar",485),("France",447),("South Korea",434),("Nigeria",385),("Oman",382),("Vietnam",367),
 ("Reunion",364),("Gabon",358),("Thailand",343)]
SUBMIT15 = [("India",6599),("China",4533),("Pakistan",4362),("United States",4211),("Spain",2191),
 ("Brazil",1894),("France",1850),("Iran",810),("South Korea",779),("South Africa",651),
 ("New Zealand",604),("Japan",586),("Mexico",541),("Taiwan",498),("United Kingdom",485)]
HOSTS20 = [("Solanum lycopersicum",5974),("Capsicum annuum",3165),("Manihot esculenta",2706),
 ("Gossypium hirsutum",1076),("Gossypium spp.",1036),("Abelmoschus esculentus",956),("Zea mays",800),
 ("Ipomoea batatas",666),("Sida acuta",508),("Cucurbita pepo",431),("Cucumis sativus",419),
 ("Carica papaya",382),("Phaseolus vulgaris",379),("Cucurbita spp.",361),("Glycine max",340),
 ("Vigna radiata",338),("Cucumis melo",322),("Ageratum conyzoides",317),("Cicer arietinum",316),
 ("Nicotiana tabacum",300)]
HOST10 = [("Solanum lycopersicum",5974,56,91),("Capsicum annuum",3165,26,34),("Manihot esculenta",2706,37,39),
 ("Gossypium hirsutum",1076,20,4),("Gossypium spp.",1036,26,10),("Abelmoschus esculentus",956,33,23),
 ("Zea mays",800,85,26),("Ipomoea batatas",666,53,39),("Sida acuta",508,61,10),("Cucurbita pepo",431,32,22)]
PATHS = [("Pakistan","United States",833),("Mexico","Spain",426),("Madagascar","France",408),
 ("Brazil","United States",402),("Gabon","Ireland",358),("DR Congo","Belgium",276),
 ("Central African Republic","France",205),("Norway","Spain",201),("Kenya","United States",189),
 ("Burkina Faso","France",158),("France","Spain",158),("Australia","New Zealand",156)]
HOST_MISMATCH = [("Manihot esculenta",2165,2619,81.2,84.1),("Zea mays",635,796,76.8,82.4),
 ("Sida acuta",378,500,71.7,79.2),("Gossypium spp.",501,1035,45.4,51.5),
 ("Cucumis sativus",95,418,19.0,27.0),("Carica papaya",77,379,16.6,24.7),
 ("Capsicum annuum",609,3136,18.1,20.8),("Solanum lycopersicum",952,5677,15.8,17.8),
 ("Abelmoschus esculentus",151,953,13.7,18.3),("Ipomoea batatas",66,640,8.2,12.9),
 ("Gossypium hirsutum",92,1071,7.1,10.4),("Cucurbita pepo",13,422,1.8,5.2)]
# genus component composition: mono, DNA-A, DNA-B, satellite (T6)
COMP_GENUS = [("Begomovirus",13517,9268,3940,78),("Betasatellite",0,46,0,3207),("Mastrevirus",3022,7,0,0),
 ("Unassigned or other",578,8,9,1114),("Colecusatellite",0,13,1,895),("Grablovirus",449,0,0,0),
 ("Curtovirus",407,0,0,0),("Ageyesisatellite",0,0,0,386),("Capulavirus",272,0,0,0),
 ("Deltasatellite",0,0,0,217),("Clecrusatellite",0,3,0,145),("Becurtovirus",143,0,0,0)]
DNA_AB = [("Begomovirus stanleyi",219,172),("Begomovirus solanumdelhiense",1045,755),
 ("Begomovirus vignaradiataindiaense",346,229),("Begomovirus manihotis",511,255),
 ("Begomovirus solanumseverugosi",283,96),("Begomovirus manihotisafricaense",468,93),
 ("Begomovirus coheni",136,1),("Begomovirus chillicapsici",156,1),
 ("Begomovirus gossypimultanense",162,0),("Begomovirus ipomoeae",46,0)]

def fig1():
    fig, axs = plt.subplots(2, 3, figsize=(15, 9.5), gridspec_kw={"width_ratios":[1.05,1.25,1]})
    ax = axs[0,0]; panel(ax,"A","PRISMA flow"); ax.axis("off"); ax.set_xlim(0,10); ax.set_ylim(0,10)
    boxes = [(9.0,"Identified records\n39,275\nGeminiviridae search 32,690\nSatellite search 6,585"),
             (6.9,"Excluded after screening\n687 (1.7%)"),(4.55,"Included records\n38,588 (98.3%)\nGeminiviridae 31,555\nSatellites 6,581  |  Unassigned 452"),
             (2.0,"Complete-like monopartite or DNA-A\n16,777\nDNA-B components 4,008\n(not complete genomes)")]
    for y,t in boxes:
        ax.add_patch(FancyBboxPatch((0.4,y-0.85),9.2,1.7,boxstyle="round,pad=0.08,rounding_size=0.25",
                                    fc="#e8eef7",ec=GREY,lw=1.2))
        ax.text(5,y,t,ha="center",va="center",fontsize=10)
    for y in (8.1,6.0,3.65): ax.annotate("",xy=(5,y-0.35),xytext=(5,y),arrowprops=dict(arrowstyle="->",lw=1.6,color=DARK))
    ax = axs[0,1]; panel(ax,"B","Genome strata of included records")
    hbar(ax,[s[0] for s in STRATA],[s[1] for s in STRATA],[s[2] for s in STRATA],"Included records (n)",xmax=11200)
    ax.tick_params(labelsize=8.8)
    ax = axs[0,2]; panel(ax,"C","Exclusion reasons")
    hbar(ax,[e[0] for e in EXCL],[e[1] for e in EXCL],RED,"Excluded records (n)",xmax=470)
    ax = axs[1,0]; panel(ax,"D","Family group separation")
    vals=[31555,6581,452]; labs=["Geminiviridae\n31,555 (81.8%)","Satellites, separate\nfamilies\n6,581 (17.1%)","Unassigned\n452 (1.2%)"]
    ax.pie(vals,colors=[BLUE,ORANGE,GREY],startangle=90,wedgeprops=dict(width=0.42,edgecolor="white",lw=2))
    ax.legend(labs,loc="center",fontsize=9.5,frameon=False,bbox_to_anchor=(0.5,-0.08))
    ax.text(0,0,"38,588\nincluded",ha="center",va="center",fontsize=11,fontweight="bold")
    ax = axs[1,1]; panel(ax,"E","Metadata completeness")
    y=np.arange(len(META))[::-1]
    ax.barh(y,[m[2] for m in META],color=TEAL,height=0.6)
    ax.barh(y,[100-m[2] for m in META],left=[m[2] for m in META],color="#e11d48",height=0.6)
    ax.set_yticks(y); ax.set_yticklabels([m[0] for m in META]); ax.set_xlim(0,118)
    ax.set_xlabel("Share of included records (%)"); ax.grid(axis="x",ls="--",alpha=0.35)
    for yi,m in zip(y,META): ax.text(101,yi,f"{m[2]:.1f}%  (n = {m[1]:,})",va="center",fontsize=9,fontweight="bold")
    ax = axs[1,2]; panel(ax,"F","Era totals, top eight plant hosts")
    eras=["1990 to 1999","2000 to 2009","2010 to 2019","2020 to 2026"]; ev=[51,3653,8309,2605]
    ax.bar(eras,ev,color=[GREY,TEAL,BLUE,ORANGE]); ax.set_ylabel("Records (n)")
    ax.grid(axis="y",ls="--",alpha=0.35); ax.tick_params(axis="x",rotation=18,labelsize=9)
    for i,v in enumerate(ev): ax.text(i,v+180,f"{v:,}",ha="center",fontweight="bold")
    ax.set_ylim(0,9600)
    fig.tight_layout(); save(fig,"Figure1_cohort_metadata.png")

def fig2():
    fig = plt.figure(figsize=(15,10)); gs = fig.add_gridspec(2,2,width_ratios=[1,1.15],height_ratios=[1.35,1])
    ax = fig.add_subplot(gs[0,0]); panel(ax,"A","Records by genus (log scale)")
    y=np.arange(len(GENERA))[::-1]
    ax.barh(y,[g[1] for g in GENERA],color=[ORANGE if g[2] else BLUE for g in GENERA],height=0.62)
    ax.set_xscale("log"); ax.set_xlim(0.8,90000); ax.set_yticks(y)
    ax.set_yticklabels([it(g[0]) if "Other" not in g[0] else g[0] for g in GENERA],fontsize=9)
    ax.set_xlabel("Included records (n, log scale)"); ax.grid(axis="x",ls="--",alpha=0.35)
    for yi,g in zip(y,GENERA): ax.text(g[1]*1.15,yi,f"{g[1]:,} ({g[1]/38588*100:.2f}%)",va="center",fontsize=8.8,fontweight="bold")
    from matplotlib.patches import Patch
    ax.legend(handles=[Patch(color=BLUE,label="Geminiviridae"),Patch(color=ORANGE,label="Satellite families")],loc="lower right",fontsize=9)
    ax = fig.add_subplot(gs[0,1]); panel(ax,"B","Complete-like share and ICTV assignment by genus")
    y=np.arange(len(GENERA))[::-1]
    ax.barh(y+0.2,[g[3] for g in GENERA],height=0.38,color=TEAL,label="Complete-like component")
    ax.barh(y-0.2,[g[4] for g in GENERA],height=0.38,color=ORANGE,label="ICTV binomial assigned")
    ax.set_yticks(y); ax.set_yticklabels([it(g[0]) if "Other" not in g[0] else g[0] for g in GENERA],fontsize=9)
    ax.set_xlim(0,122); ax.set_xlabel("Share of genus records (%)"); ax.grid(axis="x",ls="--",alpha=0.35); ax.legend(fontsize=9,loc="upper center",bbox_to_anchor=(0.5,-0.11),ncol=2,frameon=False)
    for yi,g in zip(y,GENERA):
        ax.text(g[3]+1,yi+0.2,f"{g[3]:.1f}%",va="center",fontsize=8.3)
        ax.text(g[4]+1,yi-0.2,f"{g[4]:.1f}%",va="center",fontsize=8.3)
    ax = fig.add_subplot(gs[1,0]); panel(ax,"C","Top 15 species labels")
    y=np.arange(len(SPECIES))[::-1]
    ax.barh(y,[s[1] for s in SPECIES],color=BLUE,height=0.6,label="All included records")
    ax.barh(y,[s[2] for s in SPECIES],color=TEAL,height=0.6,label="Complete-like monopartite or DNA-A")
    ax.set_yticks(y); ax.set_yticklabels([it(s[0]) if "alphasatellite" not in s[0] else s[0] for s in SPECIES],fontsize=8.8)
    ax.set_xlabel("Records (n)"); ax.set_xlim(0,3900); ax.grid(axis="x",ls="--",alpha=0.35); ax.legend(fontsize=8.8,loc="lower right")
    for yi,s in zip(y,SPECIES): ax.text(s[1]+60,yi,f"{s[1]:,}",va="center",fontweight="bold",fontsize=9)
    ax = fig.add_subplot(gs[1,1]); panel(ax,"D","ICTV name assignment and label diversity")
    cats=["ICTV assigned,\nGeminiviridae","ICTV assigned,\nsatellite families","Not assigned\n(GenBank label kept)"]
    vals=[29062,3938,5588]
    ax.bar(cats,vals,color=[BLUE,ORANGE,GREY]); ax.set_ylabel("Records (n)"); ax.grid(axis="y",ls="--",alpha=0.35)
    for i,v in enumerate(vals): ax.text(i,v+700,f"{v:,}\n({v/38588*100:.1f}%)",ha="center",fontweight="bold",fontsize=9.5)
    ax.set_ylim(0,34500); ax.tick_params(labelsize=9)
    ax.text(0.98,0.94,"Distinct assigned ICTV binomials: 710\nDistinct species labels incl. unmapped: 1,573\nGeminiviridae genera present: 18 of 18",
            transform=ax.transAxes,ha="right",va="top",fontsize=10,
            bbox=dict(boxstyle="round,pad=0.45",fc="#f1f5f9",ec=GREY))
    fig.tight_layout(); save(fig,"Figure2_genus_species.png")

ALIAS={"United States":"United States of America","South Korea":"South Korea","Iran":"Iran","Vietnam":"Vietnam",
       "Reunion":"Réunion","DR Congo":"Dem. Rep. Congo","Taiwan":"Taiwan"}
def choropleth(ax,data,cmap_name,title_n):
    geo=json.load(open(OUT/"ne_110m_admin_0_countries.geojson"))
    vals={ALIAS.get(k,k):v for k,v in data}; cmap=plt.get_cmap(cmap_name)
    lo,hi=math.log10(min(vals.values())),math.log10(max(vals.values()))
    for f in geo["features"]:
        name=f["properties"]["NAME"]; v=vals.get(name)
        fc=cmap(0.18+0.82*(math.log10(v)-lo)/(hi-lo)) if v else "#e2e8f0"
        geom=f["geometry"]; polys=geom["coordinates"] if geom["type"]=="MultiPolygon" else [geom["coordinates"]]
        for poly in polys:
            for ring in poly:
                xs,ys=zip(*ring)
                if max(xs)-min(xs)>180: continue
                ax.fill(xs,ys,fc=fc,ec="white",lw=0.35)
    ax.set_xlim(-180,180); ax.set_ylim(-58,84); ax.set_aspect(1.25); ax.axis("off")
    sm=plt.cm.ScalarMappable(cmap=cmap,norm=plt.Normalize(lo,hi))
    cb=plt.colorbar(sm,ax=ax,shrink=0.75,pad=0.01); cb.set_label("log10(records)",fontsize=9); cb.ax.tick_params(labelsize=8.5)
    ax.text(0.01,0.02,title_n,transform=ax.transAxes,fontsize=9,color=DARK)

def fig3():
    fig=plt.figure(figsize=(15,10)); gs=fig.add_gridspec(2,2,height_ratios=[1,1.05])
    ax=fig.add_subplot(gs[0,0]); panel(ax,"A","Sample country records"); choropleth(ax,SAMPLE20,"Blues","Coloured: top 20 sample countries only")
    ax=fig.add_subplot(gs[0,1]); panel(ax,"B","Submitter or reference country records"); choropleth(ax,SUBMIT15,"Reds","Coloured: top 15 submitter countries only")
    ax=fig.add_subplot(gs[1,0]); panel(ax,"C","Top 15 sample countries")
    hbar(ax,[s[0] for s in SAMPLE20[:15]],[s[1] for s in SAMPLE20[:15]],"#ea580c","Sample country records (n)",xmax=8000)
    ax=fig.add_subplot(gs[1,1]); panel(ax,"D","Top 15 submitter or reference countries")
    hbar(ax,[s[0] for s in SUBMIT15],[s[1] for s in SUBMIT15],BLUE,"Submitter or reference country records (n)",xmax=7700)
    fig.tight_layout(); save(fig,"Figure3_geography.png")

def fig4():
    fig=plt.figure(figsize=(15,10)); gs=fig.add_gridspec(2,3,width_ratios=[1.15,1.15,1])
    ax=fig.add_subplot(gs[:,0]); panel(ax,"A","Top 20 standardised plant hosts")
    hbar(ax,[h[0] for h in HOSTS20],[h[1] for h in HOSTS20],TEAL,"Records (n)",xmax=7200,italic=True)
    ax.tick_params(labelsize=9)
    ax=fig.add_subplot(gs[:,1]); panel(ax,"B","Top 10 hosts, complete-like share")
    y=np.arange(len(HOST10))[::-1]
    ax.barh(y,[h[1] for h in HOST10],color=BLUE,height=0.6,label="All included records")
    ax.barh(y,[h[1]*h[2]/100 for h in HOST10],color=TEAL,height=0.6,label="Complete-like monopartite or DNA-A (share)")
    ax.set_yticks(y); ax.set_yticklabels([it(h[0]) for h in HOST10],fontsize=9.3)
    ax.set_xlabel("Records (n)"); ax.set_xlim(0,8600); ax.grid(axis="x",ls="--",alpha=0.35); ax.legend(fontsize=8.8,loc="lower right")
    for yi,h in zip(y,HOST10): ax.text(h[1]+120,yi,f"{h[1]:,} ({h[2]}%, {h[3]})",va="center",fontsize=8.8,fontweight="bold")
    # flow subset marginals (link widths not available in workspace)
    flow=[("C","Flow subset species labels (n = 2,733)",
           [("Begomovirus coheni",891),("Begomovirus solanumdelhiense",848),("Betasatellite gossypimultanense",555),
            ("Begomovirus chillicapsici",436),("Begomovirus vignaradiataindiaense",3)],BLUE,True),
          ("D","Flow subset plant hosts",
           [("Solanum lycopersicum",1605),("Capsicum annuum",529),("Gossypium hirsutum",291),
            ("Gossypium spp.",264),("Abelmoschus esculentus",44)],TEAL,True),
          ("E","Flow subset sample countries",
           [("Pakistan",1303),("China",639),("India",530),("Iran",123),("United States",87),("Brazil",29),("Mexico",22)],"#ea580c",False)]
    # three stacked panels in right column via inset axes
    for i,(letter,title,data,color,ital) in enumerate(flow):
        # use gridspec rows by splitting: create axes manually
        pos=[0.715,0.695-i*0.325,0.265,0.235]
        ax=fig.add_axes(pos); panel(ax,letter,title)
        hbar(ax,[d[0] for d in data],[d[1] for d in data],color,"Records in subset (n)" if i==2 else "",
             xmax=max(d[1] for d in data)*1.28,italic=ital)
        ax.tick_params(labelsize=8.3); ax.title.set_fontsize(10.5)
    fig.subplots_adjust(left=0.06,right=0.98,top=0.94,bottom=0.07,wspace=0.55)
    save(fig,"Figure4_hosts_flow.png")

def ribbon(ax,x0,x1,y0a,y0b,y1a,y1b,color,alpha=0.45):
    xm=(x0+x1)/2
    verts=[(x0,y0a),(xm,y0a),(xm,y1a),(x1,y1a),(x1,y1b),(xm,y1b),(xm,y0b),(x0,y0b),(x0,y0a)]
    codes=[MplPath.MOVETO,MplPath.CURVE4,MplPath.CURVE4,MplPath.CURVE4,MplPath.LINETO,
           MplPath.CURVE4,MplPath.CURVE4,MplPath.CURVE4,MplPath.CLOSEPOLY]
    ax.add_patch(PathPatch(MplPath(verts,codes),fc=color,ec="none",alpha=alpha))

def fig5():
    fig=plt.figure(figsize=(15,10)); gs=fig.add_gridspec(2,2,width_ratios=[1.1,1])
    ax=fig.add_subplot(gs[:,0]); panel(ax,"A","Mismatch pathways, smooth flow ribbons")
    ax.axis("off")
    left={}; right={}
    for a,b,n in PATHS: left[a]=left.get(a,0)+n; right[b]=right.get(b,0)+n
    left=sorted(left.items(),key=lambda x:-x[1]); right=sorted(right.items(),key=lambda x:-x[1])
    total=sum(n for _,_,n in PATHS); gap=0.012
    def layout(items):
        pos={}; y=1.0
        for name,n in items:
            h=n/total*(1-gap*len(items)); pos[name]=(y-h,y); y-=h+gap
        return pos
    lp,rp=layout(left),layout(right)
    loff={k:v[1] for k,v in lp.items()}; roff={k:v[1] for k,v in rp.items()}
    colors=plt.get_cmap("tab10").colors
    for i,(a,b,n) in enumerate(sorted(PATHS,key=lambda x:-x[2])):
        h=n/total*(1-gap*len(left))
        ribbon(ax,0.30,0.72,loff[a]-h,loff[a],roff[b]-h,roff[b],colors[i%10],0.5)
        loff[a]-=h; roff[b]-=h
    for name,(y0,y1) in lp.items():
        ax.add_patch(Rectangle((0.27,y0),0.03,y1-y0,fc=TEAL,ec="white"))
        ax.text(0.255,(y0+y1)/2,f"{name} ({dict(left)[name]:,})",ha="right",va="center",fontsize=9.3,fontweight="bold")
    for name,(y0,y1) in rp.items():
        ax.add_patch(Rectangle((0.72,y0),0.03,y1-y0,fc="#b45309",ec="white"))
        ax.text(0.765,(y0+y1)/2,f"{name} ({dict(right)[name]:,})",ha="left",va="center",fontsize=9.3,fontweight="bold")
    ax.text(0.285,1.035,"Sample country",ha="center",fontsize=10.5,fontweight="bold",color=TEAL)
    ax.text(0.735,1.035,"Submitter country",ha="center",fontsize=10.5,fontweight="bold",color="#b45309")
    ax.set_xlim(0,1); ax.set_ylim(-0.03,1.07)
    ax=fig.add_subplot(gs[0,1]); panel(ax,"B","Top 12 mismatch pathways")
    hbar(ax,[f"{a} to {b}" for a,b,n in PATHS],[n for a,b,n in PATHS],RED,"Mismatched records (n)",xmax=980)
    ax.tick_params(labelsize=8.6)
    ax=fig.add_subplot(gs[1,1]); panel(ax,"C","Host mismatch rates, Wilson 95% intervals")
    y=np.arange(len(HOST_MISMATCH))[::-1]; rates=[m[1]/m[2]*100 for m in HOST_MISMATCH]
    cols=[RED if r>=50 else (ORANGE if r>=30 else TEAL) for r in rates]
    ax.barh(y,rates,color=cols,height=0.6)
    ax.errorbar(rates,y,xerr=[[r-m[3] for r,m in zip(rates,HOST_MISMATCH)],[m[4]-r for r,m in zip(rates,HOST_MISMATCH)]],
                fmt="none",ecolor=DARK,capsize=3,lw=1.1)
    ax.set_yticks(y); ax.set_yticklabels([it(m[0]) for m in HOST_MISMATCH],fontsize=9)
    ax.set_xlabel("Country mismatch rate (% of comparable records)"); ax.set_xlim(0,112)
    ax.grid(axis="x",ls="--",alpha=0.35)
    for yi,r,m in zip(y,rates,HOST_MISMATCH):
        ax.text(m[4]+1.5,yi,f"{r:.1f}% ({m[1]:,}/{m[2]:,})",va="center",fontsize=8.6,fontweight="bold")
    fig.tight_layout(); save(fig,"Figure5_country_mismatch.png")

def fig6():
    fig=plt.figure(figsize=(15,11)); gs=fig.add_gridspec(3,2)
    ax=fig.add_subplot(gs[0,0]); panel(ax,"A","Component composition by genus")
    y=np.arange(len(COMP_GENUS))[::-1]; left=np.zeros(len(COMP_GENUS))
    for k,(lab,color) in enumerate([("Monopartite or unsegmented",BLUE),("DNA-A",TEAL),("DNA-B",PURPLE),("Satellite component",ORANGE)]):
        vals=np.array([c[k+1] for c in COMP_GENUS],dtype=float)
        ax.barh(y,vals,left=left,color=color,height=0.62,label=lab); left+=vals
    ax.set_yticks(y); ax.set_yticklabels([it(c[0]) if "Unassigned" not in c[0] else c[0] for c in COMP_GENUS],fontsize=9)
    ax.set_xlabel("Included records (n)"); ax.grid(axis="x",ls="--",alpha=0.35); ax.legend(fontsize=8.6,loc="lower right",ncol=2)
    for yi,c in zip(y,COMP_GENUS): ax.text(sum(c[1:])+500,yi,f"{sum(c[1:]):,}",va="center",fontweight="bold",fontsize=9)
    ax.set_xlim(0,31500)
    ax=fig.add_subplot(gs[0,1]); panel(ax,"B","DNA-A and DNA-B imbalance in major species")
    y=np.arange(len(DNA_AB))[::-1]
    a_share=[a/(a+b)*100 for _,a,b in DNA_AB]; b_share=[b/(a+b)*100 for _,a,b in DNA_AB]
    ax.barh(y,a_share,color=TEAL,height=0.6,label="DNA-A share"); ax.barh(y,b_share,left=a_share,color=PURPLE,height=0.6,label="DNA-B share")
    ax.set_yticks(y); ax.set_yticklabels([it(d[0]) for d in DNA_AB],fontsize=9)
    ax.set_xlabel("Share of DNA-A plus DNA-B component records (%)"); ax.set_xlim(0,138)
    ax.grid(axis="x",ls="--",alpha=0.35); ax.legend(fontsize=9,loc="upper center",bbox_to_anchor=(0.5,-0.14),ncol=2,frameon=False)
    for yi,d in zip(y,DNA_AB):
        ratio=f"{d[1]/d[2]:.2f} to 1" if d[2] else "no DNA-B"
        ax.text(101.5,yi,f"A {d[1]:,} / B {d[2]:,} ({ratio})",va="center",fontsize=8.8,fontweight="bold")
    ax=fig.add_subplot(gs[1,0]); panel(ax,"C","Satellite composition by type and family")
    sat=[("Betasatellite type",3257,RED),("Alphasatellite type",2858,"#f59e0b"),("Deltasatellite type",215,BLUE),
         ("Type unclassified",251,GREY),("Tolecusatellitidae",3564,PURPLE),("Alphasatellitidae",3013,TEAL)]
    hbar(ax,[s[0] for s in sat],[s[1] for s in sat],[s[2] for s in sat],"Satellite records (n)",xmax=4600)
    for yi,s in zip(np.arange(len(sat))[::-1],sat):
        ax.text(s[1]+90,yi+0.32,f"{s[1]/6581*100:.1f}%",fontsize=8.6,color=DARK)
    ax=fig.add_subplot(gs[1,1]); panel(ax,"D","Leading satellite hosts, countries, helpers")
    items=[("Pepper host",1299),("Pakistan sample",2985),("India sample",1576),("China sample",551),
           ("Cotton host, G. hirsutum",701),("Cotton host, Gossypium spp.",556),("Tomato host",387),
           ("Helper B. gossypimultanense",1040)]
    items=sorted(items,key=lambda x:-x[1])
    hbar(ax,[i[0] for i in items],[i[1] for i in items],ORANGE,"Satellite records (n)",xmax=3600)
    ax.tick_params(labelsize=9)
    ax=fig.add_subplot(gs[2,0]); panel(ax,"E","Component record totals and length outliers")
    comp=[("Monopartite or unsegmented",18827,BLUE),("DNA-A",9403,TEAL),("DNA-B",4008,PURPLE),
          ("Betasatellite",3089,RED),("Alphasatellite",2726,"#f59e0b"),("Deltasatellite",205,"#0891b2")]
    hbar(ax,[c[0] for c in comp],[c[1] for c in comp],[c[2] for c in comp],"Records (n)",xmax=22500)
    ax.text(0.98,0.06,"Complete-like window, monopartite and DNA\ncomponents: 2,300 to 3,500 nt\nLong outliers above 3,500 nt: 97\nMedian 3,642 nt, maximum 25,234 nt\nLong satellite outliers: 5",
            transform=ax.transAxes,ha="right",va="bottom",fontsize=9.5,
            bbox=dict(boxstyle="round,pad=0.45",fc="#fff7ed",ec=ORANGE))
    ax=fig.add_subplot(gs[2,1]); panel(ax,"F","South Korea profile, species and hosts")
    korea=[("B. coheni",237,BLUE),("B. solanumdelhiense",65,BLUE),("B. capsicumindonesiaense",65,BLUE),
           ("B. ipomoeae",63,BLUE),("Tomato host",268,TEAL),("Sweet potato host",85,TEAL),
           ("Pepper host",44,TEAL),("Passion fruit hybrid host",33,TEAL)]
    korea=sorted(korea,key=lambda x:-x[1])
    hbar(ax,[k[0] for k in korea],[k[1] for k in korea],[k[2] for k in korea],"Korea related records (n)",xmax=330)
    ax.text(0.98,0.04,"Sample country 434; submitter country 779\nKorea related by year 787; peak 2019, n = 163\nVector Bemisia spp. n = 123, kept apart",
            transform=ax.transAxes,ha="right",va="bottom",fontsize=9.5,
            bbox=dict(boxstyle="round,pad=0.45",fc="#f1f5f9",ec=GREY))
    fig.tight_layout(); save(fig,"Figure6_components_satellites_korea.png")

def graphical_abstract():
    # Card style graphical abstract: header band, curation flow, key result
    # cards with real value mini bars, and a caution footer. All numbers are
    # the verified source values asserted in __main__ below.
    fig=plt.figure(figsize=(14,7.8)); ax=fig.add_axes([0,0,1,1]); ax.axis("off")
    ax.set_xlim(0,14); ax.set_ylim(0,7.8)
    # header band
    ax.add_patch(FancyBboxPatch((0.35,6.55),13.3,1.05,boxstyle="round,pad=0.02,rounding_size=0.18",fc="#0f3b4c",ec="none"))
    ax.text(7,7.22,"Global Geminiviridae and associated satellite records",ha="center",va="center",fontsize=19.5,fontweight="bold",color="white")
    ax.text(7,6.82,"PRISMA guided curation and metadata audit  ·  satellites kept apart from Geminiviridae",ha="center",va="center",fontsize=12.5,color="#bfe3ea")
    # curation flow strip
    flow=[("39,275","identified",BLUE),("38,588","included",TEAL),("16,777","complete-like\nmonopartite or DNA-A",PURPLE)]
    for i,(num,lab,c) in enumerate(flow):
        x=0.45+i*3.05
        ax.add_patch(FancyBboxPatch((x,5.15),2.75,1.12,boxstyle="round,pad=0.02,rounding_size=0.16",fc="white",ec=c,lw=2.2))
        ax.text(x+0.38,5.92,num,ha="left",va="center",fontsize=21,fontweight="bold",color=DARK)
        ax.text(x+0.38,5.42,lab,ha="left",va="center",fontsize=11,color=GREY)
        if i<2:
            ax.annotate("",xy=(x+2.98,5.71),xytext=(x+2.78,5.71),arrowprops=dict(arrowstyle="->",lw=2.4,color=DARK))
    ax.text(5.95,5.42,"687 excluded",ha="right",va="center",fontsize=10.5,fontweight="bold",color=RED,
            bbox=dict(boxstyle="round,pad=0.30",fc="#fef2f2",ec="#fecaca"))
    # composition stacked bar card
    x,y,w=9.75,5.15,3.8
    ax.add_patch(FancyBboxPatch((x,y),w,1.12,boxstyle="round,pad=0.02,rounding_size=0.16",fc="#fff7ed",ec=ORANGE,lw=2.2))
    ax.text(x+0.25,y+0.88,"Included composition",ha="left",va="center",fontsize=11.5,fontweight="bold",color=DARK)
    total=38588; bx=x+0.25; bw=w-0.5
    for val,c in [(31555,TEAL),(6581,ORANGE),(452,GREY)]:
        seg=bw*val/total
        ax.add_patch(Rectangle((bx,y+0.52),seg,0.20,fc=c,ec="white",lw=1.2)); bx+=seg
    ax.text(x+0.25,y+0.20,"Geminiviridae 31,555 · satellites 6,581 · unassigned 452",ha="left",va="center",fontsize=8.8,color=DARK)
    # key result cards with mini bars
    cards=[
        ("Begomovirus dominates","26,803","69.46% of included records",69.46,BLUE),
        ("ICTV names assigned","33,000","85.5% of included records",85.5,TEAL),
        ("Country attribution differs","28.17%","10,113 of 35,894 mismatch",28.17,RED),
    ]
    for i,(title,num,sub,pct,c) in enumerate(cards):
        x=0.45+i*3.42; y=2.35; w=3.18; h=2.45
        ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle="round,pad=0.02,rounding_size=0.18",fc="#f8fafc",ec="#e2e8f0",lw=1.6))
        ax.add_patch(FancyBboxPatch((x+0.10,y+h-0.15),w-0.20,0.10,boxstyle="round,pad=0.01,rounding_size=0.05",fc=c,ec="none"))
        ax.text(x+0.28,y+h-0.52,title,ha="left",va="center",fontsize=12.5,fontweight="bold",color=c)
        ax.text(x+0.28,y+1.42,num,ha="left",va="center",fontsize=27,fontweight="bold",color=DARK)
        ax.text(x+0.28,y+0.98,sub,ha="left",va="center",fontsize=11,color=GREY)
        ax.add_patch(FancyBboxPatch((x+0.28,y+0.42),w-0.56,0.24,boxstyle="round,pad=0.01,rounding_size=0.12",fc="#e2e8f0",ec="none"))
        ax.add_patch(FancyBboxPatch((x+0.28,y+0.42),(w-0.56)*pct/100,0.24,boxstyle="round,pad=0.01,rounding_size=0.12",fc=c,ec="none"))
    # largest species cohorts card
    x,y,w,h=10.71,2.35,2.84,2.45
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle="round,pad=0.02,rounding_size=0.18",fc="#f8fafc",ec="#e2e8f0",lw=1.6))
    ax.add_patch(FancyBboxPatch((x+0.10,y+h-0.15),w-0.20,0.10,boxstyle="round,pad=0.01,rounding_size=0.05",fc=ORANGE,ec="none"))
    ax.text(x+0.25,y+h-0.52,"Largest species cohorts",ha="left",va="center",fontsize=12.5,fontweight="bold",color=ORANGE)
    for j,(name,val) in enumerate([(r"$\it{B.\ coheni}$",3294),(r"$\it{B.\ solanumdelhiense}$",2559)]):
        yy=y+1.42-j*0.78
        ax.text(x+0.25,yy+0.22,name,ha="left",va="center",fontsize=11.5,color=DARK)
        ax.text(x+w-0.25,yy+0.22,f"{val:,}",ha="right",va="center",fontsize=12.5,fontweight="bold",color=DARK)
        ax.add_patch(FancyBboxPatch((x+0.25,yy-0.18),w-0.5,0.18,boxstyle="round,pad=0.01,rounding_size=0.09",fc="#e2e8f0",ec="none"))
        ax.add_patch(FancyBboxPatch((x+0.25,yy-0.18),(w-0.5)*val/3294,0.18,boxstyle="round,pad=0.01,rounding_size=0.09",fc=ORANGE,ec="none"))
    # caution chips and takeaway
    chips=["DNA-B: 4,008 component records, not complete genomes",
           "Sample country ≠ submitter country",
           "Complete-like is a length class"]
    cx=0.45
    for chip in chips:
        width=0.30+len(chip)*0.082
        ax.add_patch(FancyBboxPatch((cx,1.62),width,0.42,boxstyle="round,pad=0.01,rounding_size=0.21",fc="#eef6f8",ec="#bfe3ea",lw=1.2))
        ax.text(cx+width/2,1.83,chip,ha="center",va="center",fontsize=10.5,color="#0f3b4c")
        cx+=width+0.28
    ax.text(7,0.95,"A clear and safe starting point for genome, host, and geographic analyses",ha="center",va="center",fontsize=15,fontweight="bold",color=DARK)
    ax.text(7,0.48,"Use sample country for geography and submitter country for provenance. Keep satellites and DNA-B components apart from complete genomes.",
            ha="center",va="center",fontsize=11,color=GREY)
    save(fig,"GraphicalAbstract.png")

if __name__=="__main__":
    # arithmetic cross checks from source workbook
    assert 32690+6585==39275 and 39275-687==38588 and 31555+6581+452==38588
    assert sum(s[1] for s in STRATA)==38588 and sum(e[1] for e in EXCL)==687
    assert 9205+7572==16777 and 3257+2858+215+251==6581 and 3564+3013+4==6581
    assert abs(10113/35894*100-28.17)<0.01 and abs(33000/38588*100-85.5)<0.05
    fig1(); fig2(); fig3(); fig4(); fig5(); fig6(); graphical_abstract()
    print("All arithmetic checks passed")
