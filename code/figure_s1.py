"""Calculate the concentration-specific probabilities and draw Figure S1."""
import csv
from pathlib import Path
import numpy as np

DATA = Path(__file__).resolve().parents[1] / "results"

# Geographic boundaries, region order and sign convention match Figure 3g–i.
BOUNDS = {
    "Global": None,
    "CC": ((25, 45), (-130, -115)),
    "EP": ((-10, 10), (-160, -80)),
    "EIO": ((-40, -10), (90, 120)),
    "TS": ((-40, -20), (145, 175)),
    "TNA": ((30, 50), (-50, -10)),
    "Med": ((30, 46), (-6, 37)),
    "GS": ((25, 45), (-80, -50)),
    "SO": ((-70, -40), None),
}
PSCS = ("Pico", "Nano", "Micro")
TEST_FILE = "figure3_underestimation_tests.csv"
MINGROUP = 10


def read_csv(path):
    with path.open(newline="", encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))


def region_mask(code, lat, lon):
    if code == "Global":
        return np.ones(len(lat), dtype=bool)
    (south, north), extent = BOUNDS[code]
    mask = (lat >= south) & (lat <= north) & np.isfinite(lon)
    if extent:
        west, east = extent
        mask &= (lon >= west) & (lon <= east)
    return mask


def report(bias, deviation, mask):
    row = {"N": int(mask.sum())}
    for side, condition in (("above", deviation > 0), ("below", deviation < 0)):
        subset = bias[mask & condition]
        n = len(subset)
        row["N_" + side] = n
        for label, event in (("under", subset < 0), ("over", subset > 0)):
            prefix = label + "_" + side
            count = int(event.sum())
            row[prefix + "_n"] = count
            row[prefix + "_pct"] = 100 * count / n if n else None
    assert row["N_above"] + row["N_below"] == row["N"]
    nmin = min(row["N_above"], row["N_below"])
    for kind in ("under", "over"):
        row[kind + "_above_minus_below_pp"] = (
            row[kind + "_above_pct"] - row[kind + "_below_pct"] if nmin else None
        )
    row["status"] = "missing" if not nmin else ("sparse" if nmin < MINGROUP else "shown")
    return row


def calculate_rates():
    tests = read_csv(DATA / TEST_FILE)
    assert [(r["Code"], r["PSC"]) for r in tests] == [(r, p) for r in BOUNDS for p in PSCS]
    raw = read_csv(DATA / "residuals.csv")

    def col(name):
        x = np.array([float(r[name]) for r in raw])
        assert np.isfinite(x).all(), name
        return x

    c, b, lat, lon = [col(x) for x in ("C", "B", "lat", "lon")]
    assert np.all(c > 0)
    lon = (lon + 180) % 360 - 180
    residual = {p: col(p.lower() + "_frac_residual") for p in PSCS}
    np.testing.assert_allclose(sum(residual.values()), 0, atol=1e-10, rtol=0)
    log_c = np.log10(c)
    lower, upper = np.percentile(log_c, [5, 95])
    # Use the original log-grid boundaries. All intervals include the right
    # edge, with the 5th percentile additionally included in the first bin.
    edges = np.linspace(-2, 2, 13)
    six = np.r_[lower, edges[(edges > lower) & (edges < upper)], upper]
    three = six[::2]
    assert len(six) == 7 and np.allclose(three[1:3], [-2/3, 0])
    limits = 10.0 ** three
    pooled = (log_c >= lower) & (log_c <= upper)
    assert (b[pooled] != 0).all()
    for dev in residual.values():
        assert (dev[pooled] != 0).all()
    coarse = np.searchsorted(three[1:-1], log_c, side="left") + 1
    fine = np.searchsorted(six[1:-1], log_c, side="left") + 1
    np.testing.assert_array_equal(coarse[pooled], (fine[pooled] + 1) // 2)
    print(f"{len(c)} matchups. Central N = {pooled.sum()}. Boundaries: {limits}.")
    rows = []
    for t in tests:
        psc, code = t["PSC"], t["Code"]
        selected = pooled & region_mask(code, lat, lon)
        for j, name in enumerate(["Pooled", "Low", "Medium", "High"]):
            mask = selected if not j else selected & (coarse == j)
            result = report(b, residual[psc], mask)
            rows.append(dict(Region=t["Region"], Code=code, PSC=psc, Bin=j, Group=name,
                             lower_mg_m3=limits[j - 1] if j else limits[0],
                             upper_mg_m3=limits[j] if j else limits[-1], **result))
            if not j:
                for key, check in (("N","N"), ("N_above","N_above"), ("N_below","N_below"),
                                   ("under_above_n","Under_above"), ("under_below_n","Under_below")):
                    assert result[key] == int(t[check]), (psc, code, key, result[key], t[check])
    with (DATA / "rates_three.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


# Draw the three rows of Figure S1.
import math

from reportlab.pdfgen.canvas import Canvas
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor


calculate_rates()
src = DATA
dest = src
def read(file):
    with (src / file).open(newline="") as f:
        return list(csv.DictReader(f))
data=read("rates_three.csv")
tests=read("figure3_underestimation_tests.csv")
rows={(r["PSC"],r["Code"],int(r["Bin"])):r for r in data}
regions=dict((r["Code"],r["Region"]) for r in tests)
classes={"Pico":"Picophytoplankton","Nano":"Nanophytoplankton","Micro":"Microphytoplankton"}
assert len(rows)==len(data)==108 and len(tests)==27
for r in tests:
    rr=[rows[r["PSC"],r["Code"],b] for b in range(4)]
    for key,field in [("N","N"),("N_below","N_below"),("N_above","N_above"),("under_below_n","Under_below"),("under_above_n","Under_above")]:
        assert int(rr[0][key])==int(r[field])==sum(int(s[key]) for s in rr[1:])
    assert abs(float(rr[0]["under_above_minus_below_pp"])-float(r["delta_pp"]))<1e-8
    for row in rr:
        nb,na=int(row["N_below"]),int(row["N_above"])
        assert na+nb==int(row["N"])
        for side in ["above","below"]:
            assert int(row["under_"+side+"_n"])+int(row["over_"+side+"_n"])==int(row["N_"+side])
        assert row["status"]==("missing" if not min(na,nb) else "sparse" if min(na,nb)<10 else "shown")
        if min(na,nb):
            d=100*(int(row["under_above_n"])/na-int(row["under_below_n"])/nb)
            assert abs(d-float(row["under_above_minus_below_pp"]))<1e-8
for psc in classes:
    assert all(int(rows[psc,"Global",j]["N"]) == int(rows["Pico","Global",j]["N"]) for j in range(4))
    assert math.isclose(float(rows[psc,"Global",1]["upper_mg_m3"]),10**(-2/3))
for b in range(4):
    for region in regions:
        assert len({sum(int(rows[psc,region,b]["under_"+k+"_n"]) for k in ("below","above")) for psc in classes})==1
print("All 27 pooled comparisons match Figure 3. Verified 81 concentration comparisons and all numerators and denominators.")
# Use a locally installed font if available. Helvetica is built into ReportLab.
regular, boldface = "Helvetica", "Helvetica-Bold"
font_dir = Path("/System/Library/Fonts/Supplemental")
if (font_dir / "Arial.ttf").is_file() and (font_dir / "Arial Bold.ttf").is_file():
    regular, boldface = "Arial", "ArialBold"
    pdfmetrics.registerFont(TTFont(regular, str(font_dir / "Arial.ttf")))
    pdfmetrics.registerFont(TTFont(boldface, str(font_dir / "Arial Bold.ttf")))
from decimal import Decimal,ROUND_HALF_UP

ink='#142D40'
light='#EBF2F6'
pale='#F5F7F8'
rule='#B7C7D1'
mid='#78909F'
mute='#526777'
quiet='#71828B'
purple='#6542A2'
green='#006F5E'
white='#FFFFFF'
rshort=['Global','California\nCurrent','Equatorial\nPacific','East Indian\nOcean','Tasman Sea','Temperate\nNorth Atlantic','Mediterranean','Gulf Stream','Southern\nOcean']
edges = [float(rows["Pico", "Global", 1]["lower_mg_m3"])]
edges.extend(float(rows["Pico", "Global", j]["upper_mg_m3"]) for j in (1,2,3))
assert math.isclose(edges[2],1)
subheads = [(label, f'{a:.3g}–{b:.3g}') for label,a,b in zip(
    ('Low','Intermediate','High'), edges, edges[1:])]
# Keep the original precision for values below 0.1.
subheads[0] = ('Low', f'{edges[0]:.3f}–{edges[1]:.3f}')
def color(s):return HexColor(s) if isinstance(s,str) else s
def start(name, width, height):
    global cv, W,H,path,marks
    marks=[]
    path=dest/(name+'.pdf')
    W,H=width,height
    cv=Canvas(str(path),pagesize=(W+4,H+4),invariant=True)
    cv.translate(2,2)
    cv.setTitle('Figure S1. Probability of satellite Chl-a underestimation by phytoplankton size class and HPLC Chl-a concentration')
    cv.setAuthor('Jiongqiu Ren and coauthors')
def text(x,y,value,size=8,bold=False,shade=ink,anchor='center',maxwd=999):
    font = boldface if bold else regular
    s=str(value)
    w=pdfmetrics.stringWidth(s,font,size)
    assert w<=maxwd,(s,w,maxwd)
    x0=x-{'left':0,'center':w/2,'right':w}[anchor]
    assert x0>=-.01 and x0+w<=W+.01 and 0<=y<=H,(s,x,y,w)
    cv.setFont(font,size)
    cv.setFillColor(color(shade))
    cv.drawString(x0,H-y-.337*size,s)
    marks.append((s,x0,y,w,size))
    return x0+w
def rect(x,y,w,h,co):
    cv.setFillColor(color(co))
    cv.rect(x,H-y-h,w,h,fill=1,stroke=0)
def line(x,y,u,v,co=rule,th=.48,dash=None):
    cv.setStrokeColor(color(co))
    cv.setLineWidth(th)
    cv.setDash(dash or [])
    cv.line(x,H-y,u,H-v)
    cv.setDash([])
def dot(x,y,co,r=2.38):
    cv.setFillColor(color(co))
    cv.setStrokeColor(color(white))
    cv.setLineWidth(.5)
    cv.circle(x,H-y,r,stroke=1,fill=1)
def mg(x,y,sz):
    end=text(x,y,'(mg m',sz,False,mute,'left')
    end=text(end,y-.36*sz,'−3',sz*.73,False,mute,'left')
    text(end,y,')',sz,False,mute,'left')
def rounded(value,plus=False):
    a=Decimal(str(round(abs(value),10))).quantize(Decimal('0.1'),rounding=ROUND_HALF_UP)
    return ('−' if value < 0 and a else '+' if plus and a else '') + format(a,'.1f')
def extract(p,code,b):
    r=rows[p,code,b]
    vals=[]
    for sd in ('below','above'):
        n=int(r['N_'+sd]);u=int(r['under_'+sd+'_n'])
        rate=100*u/n if n else None
        if n: assert abs(rate-float(r['under_'+sd+'_pct']))<1e-9
        vals.append((rate,n))
    delta=vals[1][0]-vals[0][0] if min(t[1] for t in vals)>=10 else None
    assert (delta is not None)==(r['status']=='shown')
    if delta is not None: assert abs(delta-float(r['under_above_minus_below_pp']))<1e-8
    return vals,delta
def finish():
    for i,(s,x,y,w,h) in enumerate(marks):
        for t,x1,y1,w1,h1 in marks[:i]:
            if min(x+w,x1+w1)>max(x,x1)+.1 and abs(y-y1)<.38*(h+h1):
                raise ValueError(f'text overlap at {x,y}: {s!r} vs {t!r}')
    cv.showPage();cv.save()
    print("Saved", path)

def topkey():
    text(1.3,6.3,'Underestimation probability (%)',10.3,True,ink,'left')
    dot(180,6.3,purple,3.3)
    text(186.2,6.3,'Below global mean',8.45,True,purple,'left')
    dot(275,6.3,green,3.3)
    text(281.2,6.3,'Above global mean',8.45,True,green,'left')
    text(W-1.6,6.3,'Δ = above − below (pp)',8.4,True,ink,'right')
    line(0,15,W,15,mid,.65)
def grouphead(left,top):
    w=(W-left)/3
    text(1.4,top+7.7,'HPLC Chl-a',8.1,True,ink,'left')
    mg(1.4,top+18.7,8)
    for j,(name,limits) in enumerate(subheads):
        x=left+w*j
        text(x+w/2,top+7.3,name,9.8,True)
        text(x+w/2,top+18.4,limits,8.5,False,mute)
        line(x,top+1,x,top+24.5)
    line(0,top+26.7,W,top+26.7,mid,.7)
def dot_table():
    left=55.5
    rh=17.65
    interval=9*rh+21.6
    start('figureS1_probabilities',492,43.5+interval*3-6)
    topkey();grouphead(left,15.8)
    w=(W-left)/3
    for i,psc in enumerate(classes):
        top=43.5+interval*i
        title_y=top+8
        y0=top+15.6
        end=y0+rh*9
        text(1.5,title_y,'abc'[i],9.7,True,ink,'left')
        text(12.5,title_y,psc,9.2,True,ink,'left')
        for k,code in enumerate(regions):
            y=y0+rh*k
            ym=y+rh/2
            if not k or k%2==0: rect(0,y,W,rh,light if not k else pale)
            lines=rshort[k].split('\n')
            for l,s in enumerate(lines):
                text(1.3,ym+(l-(len(lines)-1)/2)*7.6,s,8.05 if not k else 7.45,not k,ink,'left',left-2.5)
        for j in range(3):
            x=left+w*j
            lo=x+7.1; hi=x+w-82.8
            num=(x+w-63.5,x+w-37.5)
            diff=x+w-12.6
            line(x,top+1.5,x,end,rule,.55)
            for q in range(5):
                xq=lo+(hi-lo)*q/4
                if q%2==0: text(xq-(1.85 if q==4 else 0),title_y+0.5,q*25,7.0,False,mute)
                line(xq,y0,xq,end,mid if q==2 else '#DAE3E7',.65 if q==2 else .43,[2.5,2.1] if q==2 else None)
            text(num[0],title_y,'Below',7.6,True,purple)
            text(num[1],title_y,'Above',7.6,True,green)
            text(diff,title_y,'Δ',8.7,True)
            line(x+w-25.1,y0,x+w-25.1,end,'#D0DDE2',.4)
            line(x+w-75.9,top+2.3,x+w-75.9,end,'#D0DDE2',.4)
            for k,code in enumerate(regions):
                y=y0+(k+.5)*rh
                pair,d=extract(psc,code,j+1)
                if d is not None:
                    x1=lo+pair[0][0]*(hi-lo)/100
                    x2=lo+pair[1][0]*(hi-lo)/100
                    # Stagger close pairs only in the vertical direction to preserve x positions.
                    h=2.1 if abs(x1-x2)<4.9 else 0
                    line(x1,y+h,x2,y-h,'#728491',1.35 if not k else 1.12)
                    dot(x1,y+h,purple,2.62 if k==0 else 2.37)
                    dot(x2,y-h,green,2.62 if k==0 else 2.37)
                for s,(rate,n) in enumerate(pair):
                    co=quiet if n<10 else (purple,green)[s]
                    text(num[s],y-3.5,rounded(rate) if n else '–',8,True,co)
                    text(num[s],y+4,f'({n})',6.85,False,mute)
                text(diff,y,rounded(d,True) if d is not None else '–',8,not k,ink if d is not None else mid)
        line(0,y0,W,y0,rule,.48)
        line(0,y0+rh,W,y0+rh,rule,.55)
        line(0,end,W,end,mid,.6)
    finish()
if __name__=='__main__':
    dot_table()
