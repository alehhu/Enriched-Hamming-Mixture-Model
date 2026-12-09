# Step 4 of the reading of Figure 3.12 of Leone's thesis.
# Places every patient in the two images with the maps fitted by fit2.R
# (coefficients copied below in `cal`), and reads the colour of the 9 x 9
# pixels around that point. The majority colour is the patient's cluster;
# a "*" is added when more than one colour is seen there (an overlapping dot).
# Output: est.csv with the true class and the readings of Figures 3.11 and 3.12.
# Next step: ari.R, ub.R, rand.R.
# Run from reproduction/lbp/figure_check:  python3 samp2.py
import numpy as np, csv
from PIL import Image
from collections import Counter
rows=list(csv.DictReader(open("mca.csv")))
cal={"img-000.png":((630.97,727.78,6.95),(1013.28,10.08,-977.84)),"img-005.png":((754,885.87,7.83),(1112.27,8.84,-978.68))}
ref={"R":(248,118,109),"G":(0,186,56),"B":(97,156,255)}
def cls(px):
    d={k:sum((px[i]-v[i])**2 for i in range(3)) for k,v in ref.items()}
    k=min(d,key=d.get); return k if d[k]<2500 else None
res={}
for f,(cx,cy) in cal.items():
    a=np.asarray(Image.open(f).convert("RGB")).astype(int); labs=[]
    for r in rows:
        u,v=float(r["d1"]),float(r["d2"])
        x=cx[0]+cx[1]*u+cx[2]*v; y=cy[0]+cy[1]*u+cy[2]*v
        votes=Counter()
        for dx in range(-4,5):
            for dy in range(-4,5):
                c=cls(a[int(round(y))+dy,int(round(x))+dx])
                if c: votes[c]+=1
        labs.append(votes.most_common(1)[0][0]+("" if len(votes)==1 else "*") if votes else "?")
    res[f]=labs
g=[r["g"] for r in rows]
for f in res: print(f, sorted(Counter(zip(g,res[f])).items()))
with open("est.csv","w") as fh:
    fh.write("truth,fig311,fig312\n")
    for t,a,b in zip(g,res["img-000.png"],res["img-005.png"]): fh.write(f"{t},{a},{b}\n")
