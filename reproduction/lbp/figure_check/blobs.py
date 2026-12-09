# Step 2 of the reading of Figure 3.12 of Leone's thesis.
# Finds the coloured dots in the two figure images extracted from the PDF
# (img-000.png = Figure 3.11, true classes; img-005.png = Figure 3.12, Leone's
# estimate): pixels close to ggplot's red, green or blue are grouped into
# connected blobs. Output: img-*.png.blobs.csv, one row per blob with its
# colour, centre (x, y) and size n in pixels (two overlapping dots give one
# large blob). Next step: fit2.R.
# Run from reproduction/lbp/figure_check:  python3 blobs.py
import numpy as np, csv, sys
from PIL import Image
from collections import deque
ref={"R":(248,118,109),"G":(0,186,56),"B":(97,156,255)}
def blobs(f):
    a=np.asarray(Image.open(f).convert("RGB")).astype(int)
    H,W,_=a.shape; lab=np.full((H,W),"",dtype=object)
    res=[]
    for k,v in ref.items():
        m=((a-np.array(v))**2).sum(2)<2500
        seen=np.zeros_like(m)
        ys,xs=np.nonzero(m)
        for y,x in zip(ys,xs):
            if seen[y,x]: continue
            q=deque([(y,x)]); seen[y,x]=1; pts=[]
            while q:
                cy,cx=q.popleft(); pts.append((cy,cx))
                for ny,nx in ((cy+1,cx),(cy-1,cx),(cy,cx+1),(cy,cx-1)):
                    if 0<=ny<H and 0<=nx<W and m[ny,nx] and not seen[ny,nx]:
                        seen[ny,nx]=1; q.append((ny,nx))
            p=np.array(pts); res.append((k,p[:,1].mean(),p[:,0].mean(),len(p)))
    return res
for f in ["img-000.png","img-005.png"]:
    b=blobs(f); sz=np.array([r[3] for r in b])
    print(f,len(b),"median size",np.median(sz), "sizes>1.5med",(sz>1.5*np.median(sz)).sum(), "tiny",(sz<0.3*np.median(sz)).sum())
    with open(f+".blobs.csv","w") as fh:
        fh.write("col,x,y,n\n")
        for r in b: fh.write("%s,%.2f,%.2f,%d\n"%r)
