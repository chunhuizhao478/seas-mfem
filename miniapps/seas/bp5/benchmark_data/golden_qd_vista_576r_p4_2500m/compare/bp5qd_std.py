import sys, os, glob, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
YR = 365.25*86400.0
RUN, PREFIX, LABEL, B, OUT, PDFNAME = sys.argv[1:7]
ST = [(-36,0),(-16,0),(0,0),(16,0),(36,0),(-24,10),(-16,10),(0,10),(16,10),(0,22)]
def nm(s,d): return "strk%+03ddp%+03d" % (s,d)
def load(p):
    r = []
    for l in open(p, errors="replace"):
        w = l.split()
        if not w or l.lstrip().startswith("#"): continue
        try: v = [float(x) for x in w[:8]]
        except ValueError: continue
        if len(v) == 8: r.append(v)
    a = np.array(r); a = a[np.argsort(a[:,0], kind="stable")]
    return a[np.concatenate([[True], np.diff(a[:,0]) > 0])]
REFS = [("Tandem P4 2.5 km (uphoff.2)", lambda s,d: f"{B}/scec_tandem/bp5qd_tandem_p4_x2_{s}_x3_{d}.txt", dict(color="#4f7fbf", lw=0.9)),
        ("Tandem P6 4 km (uphoff)", lambda s,d: f"{B}/scec_tandem/bp5qd_tandem_p6_x2_{s}_x3_{d}.txt", dict(color="#9a86b8", lw=0.9, ls="--")),
        ("Tri-BIE", lambda s,d: f"{B}/scec_trible/bp5qd_tribie_x2_{s}_x3_{d}.txt", dict(color="#5aa786", lw=0.9)),
        ("EQsim", lambda s,d: f"{B}/scec_eqsim/bp5qd_eqsim_x2_{s}_x3_{d}.txt", dict(color="#a0a0a0", lw=0.9))]
OURS = (LABEL, lambda s,d: f"{RUN}/{PREFIX}_fltst_{nm(s,d)}.txt", dict(color="#d62728", lw=1.3))
SRC = REFS + [OURS]
missing = []
D = {}
for lab, f, sty in SRC:
    D[lab] = {}
    for st in ST:
        p = f(*st)
        if os.path.exists(p): D[lab][st] = load(p)
        else: missing.append(f"{lab}: {nm(*st)}")
def onsets(dd):
    c = []
    for a in dd.values():
        up = a[:,3] >= -3; i = np.nonzero(up[1:] & ~up[:-1])[0]+1; c += list(a[i,0])
        if up[0]: c.append(a[0,0])
    c.sort(); e = []
    for t in c:
        if not e or t-e[-1] > 50*YR: e.append(t)
    return e
at = lambda a,t,c: float(np.interp(t, a[:,0], a[:,c]))
T = max(a[-1,0] for a in D[LABEL].values())/YR
lines = [f"Event onsets (first V >= 1e-3 m/s at any station), intervals, and coseismic slip per event (slip at onset+1000 s minus onset-60 s). Ours to {T:.1f} yr."]
for lab, f, sty in SRC:
    E = onsets(D[lab]); iv = np.diff(E)/YR
    lines.append(f"{lab}")
    lines.append("   onsets (yr):   " + " ".join(f"{e/YR:8.2f}" for e in E[:9]))
    lines.append("   intervals:     " + " ".join(f"{x:8.2f}" for x in iv[:8]) + (f"   mean from 2nd: {np.mean(iv[1:]):.2f}" if len(iv) > 1 else ""))
    for st in [(0,10),(0,0)]:
        if st in D[lab]:
            a = D[lab][st]
            sl = [at(a,E[k]+1000,1)-at(a,E[k]-60,1) for k in range(len(E)) if E[k]+1000 <= a[-1,0]]
            lines.append(f"   slip {nm(*st)}: " + " ".join(f"{x:8.3f}" for x in sl[:9]))
if missing: lines.append("Missing station files: " + "; ".join(missing))
else: lines.append("No station file missing in any code.")
os.makedirs(OUT, exist_ok=True)
open(f"{OUT}/summary.txt","w").write("\n".join(lines)+"\n")
Q = [(1,"slip_2 (m)",None),(2,"slip_3 (m)",None),(3,"slip_rate_2 (m/s, linear)","lin"),(3,"log10 slip_rate_2 (m/s)",None),
     (4,"slip_rate_3 (m/s, linear)","lin"),(5,"shear_stress_2 (MPa)",None),(6,"shear_stress_3 (MPa)",None),(7,"state (log10 s)",None)]
with PdfPages(f"{OUT}/{PDFNAME}") as pdf:
    fig = plt.figure(figsize=(13,13)); fig.text(0.02,0.98,"\n".join(lines), va="top", family="monospace", fontsize=7.5)
    fig.suptitle(f"SCEC BP5-QD: {LABEL} vs references - summary", fontsize=11)
    pdf.savefig(fig); fig.savefig(f"{OUT}/p-00.png", dpi=110); plt.close(fig)
    for i, st in enumerate(ST):
        fig, axs = plt.subplots(4,2, figsize=(13,13), sharex=True); axs = axs.ravel()
        for ax, (c, lab, tr) in zip(axs, Q):
            for l, f, sty in SRC:
                if st not in D[l]: continue
                a = D[l][st]; m = a[:,0] <= 1800*YR; y = a[m,c]
                ax.plot(a[m,0]/YR, 10**y if tr == "lin" else y, label=l, **sty)
            ax.set_ylabel(lab, fontsize=8); ax.grid(alpha=.3); ax.tick_params(labelsize=7)
        axs[0].legend(fontsize=7); axs[6].set_xlabel("time (yr)"); axs[7].set_xlabel("time (yr)"); axs[0].set_xlim(0,1800)
        fig.suptitle(f"SCEC BP5-QD fltst_{nm(*st)}: {LABEL} (red, to {T:.0f} yr) vs Tandem P4/P6, Tri-BIE, EQsim", fontsize=10)
        fig.tight_layout(); pdf.savefig(fig); fig.savefig(f"{OUT}/p-{i+1:02d}.png", dpi=110); plt.close(fig)
print("pages", 11, "T", round(T,1), "missing", missing)
