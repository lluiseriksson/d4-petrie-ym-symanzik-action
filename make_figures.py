"""
Generate 3 publication-grade Type-42 vector PDF figures for ARR-2026-58SZXJ9RTC8KW88Z
on OVH Limburgo (/srv/venv/science).
"""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

plt.rcParams.update({
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "font.family": "serif",
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.labelsize": 9.5,
    "legend.fontsize": 8.2,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "axes.linewidth": 0.8,
})

OUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "figures")
os.makedirs(OUT_DIR, exist_ok=True)

# ---------------------------------------------------------------------------
# FIGURE 1: Exhaustive Length<=4 Classification, Tr(F^3) Anomaly & OS-RP
# ---------------------------------------------------------------------------
def make_fig1():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.3), gridspec_kw={"width_ratios": [1.35, 1.0]})

    names = [
        "Petrie $P_{\\mathrm{tet}}$\n(4-link, 3D)",
        "$K_3$ Triangle\n(3-link, 2D)",
        "Skew Chair\n(4-link, 3D)",
        "Orth. Square\n(4-link, 2D)",
        "$60^\\circ$ Rhombus\n(4-link, 2D)",
        "$1\\times 2$ Rect.\n(6-link, 2D)",
        "$A_2$ Hexagon\n(6-link, 2D)",
    ]
    cf3_vals = [0.0, 1/96, 1/96, 1/48, 1/48, 5/96, 5/96]
    cf3_labels = ["0 (EXACT)", "+1/96", "+1/96", "+1/48", "+1/48", "+5/96", "+5/96"]
    colors = ["#0b7a4b", "#2a6f97", "#7c8996", "#c85a32", "#c85a32", "#8d3b3b", "#8d3b3b"]

    y = np.arange(len(names))
    bars = ax1.barh(y, [v * 96 for v in cf3_vals], color=colors, edgecolor="#222222", linewidth=0.7, height=0.62)
    ax1.axvline(1.0, color="#a03030", linestyle="--", linewidth=1.0, alpha=0.85, label="Non-Petrie lower bound ($+1/96$)")
    ax1.axvspan(1.0, 6.2, color="#f9e6e6", alpha=0.35, zorder=0)
    ax1.set_yticks(y)
    ax1.set_yticklabels(names)
    ax1.invert_yaxis()
    ax1.set_xlabel(r"Normalized on-shell anomaly $96\,c_{F^3}^{\mathrm{comm}}$ (unit edge $a=1$, $\mathcal{L}_{\mathrm{YM}}=\frac{1}{4}\|F\|^2$)")
    ax1.set_title("(a) On-shell non-Abelian $O(a^2)$ $\\mathrm{Tr}(F^3)$ anomaly across $D_4$ loops")
    ax1.set_xlim(-0.25, 6.15)
    ax1.grid(axis="x", linestyle=":", alpha=0.5)

    for yi, (val, lbl) in enumerate(zip(cf3_vals, cf3_labels)):
        xpos = val * 96 + 0.12
        fw = "bold" if yi == 0 else "normal"
        col = "#0b7a4b" if yi == 0 else "#222222"
        ax1.text(xpos, yi, lbl, va="center", ha="left", fontsize=8.5, fontweight=fw, color=col)
    ax1.legend(loc="lower right", frameon=True, framealpha=0.92)

    # Panel (b): Max coordinate span & per-vertex multiplicity for all 5 length<=4 orbits
    orbits = ["$K_3$ Tri.\n(32/v)", "$P_{\\mathrm{tet}}$\n(72/v)", "Orth. Sq.\n(18/v)", "$60^\\circ$ Rh.\n(48/v)", "Skew Ch.\n(144/v)"]
    spans = [1, 1, 2, 2, 2]
    bcols = ["#2a6f97", "#0b7a4b", "#c85a32", "#c85a32", "#7c8996"]
    x2 = np.arange(len(orbits))
    ax2.bar(x2, spans, color=bcols, edgecolor="#222222", linewidth=0.8, width=0.56)
    ax2.axhline(1.0, color="#0b7a4b", linestyle="--", linewidth=1.1, label="Zero-straddling threshold ($\\max\\Delta x_\\mu \\leq 1$)")
    ax2.set_xticks(x2)
    ax2.set_xticklabels(orbits, fontsize=8.2)
    ax2.set_yticks([0, 1, 2])
    ax2.set_ylim(0, 2.55)
    ax2.set_ylabel(r"Max coordinate span $\max_\mu \Delta x_\mu$")
    ax2.set_title(r"(b) Coordinate span & $\theta_\mu$ straddling structure")
    ax2.grid(axis="y", linestyle=":", alpha=0.5)
    tags = ["Zero-strad.\nOS-RP", "Zero-strad.\nOS-RP ($c_{F^3}=0$)", "$\\theta_0$-sym.\n(Seiler RP)", "$\\theta_0$-asym.\n(breaks RP)", "$\\theta_0$-sym.\n(Seiler RP)"]
    for xi, (spv, tg) in enumerate(zip(spans, tags)):
        col = "#0b7a4b" if xi == 1 else ("#2a6f97" if xi in (0, 2, 4) else "#9b2c2c")
        fw = "bold" if xi == 1 else "normal"
        ax2.text(xi, spv + 0.08, tg, ha="center", va="bottom", fontsize=7.4, fontweight=fw, color=col)
    ax2.legend(loc="upper left", frameon=True, framealpha=0.92, fontsize=7.8)

    fig.tight_layout(pad=1.3)
    fig.savefig(os.path.join(OUT_DIR, "fig1_len4_classification_and_os_rp.pdf"), bbox_inches="tight")
    plt.close(fig)

# ---------------------------------------------------------------------------
# FIGURE 2: Tetrahedral Bianchi Mechanism & 4D Brillouin-Zone Spectrum
# ---------------------------------------------------------------------------
def build_d4_pos_roots():
    roots = []
    for i in range(4):
        for j in range(i + 1, 4):
            for s1 in (-1, 1):
                for s2 in (-1, 1):
                    v = [0, 0, 0, 0]; v[i] = s1; v[j] = s2
                    roots.append(tuple(v))
    pos = [r for r in roots if r > tuple(-x for x in r)]
    return roots, pos

def compute_M_tri_and_sq(p, roots, pos_roots):
    # Compute 12x12 Hermitian Abelian quadratic matrices M_tri(p) and M_sq(p) per vertex
    pos_idx = {r: i for i, r in enumerate(pos_roots)}
    def vdot(a, b): return sum(x*y for x,y in zip(a,b))
    def vadd(a, b): return tuple(x+y for x,y in zip(a,b))
    def vsub(a, b): return tuple(x-y for x,y in zip(a,b))
    def vneg(a): return tuple(-x for x in a)

    # K3 triangles incident to 0
    tris = []
    for i, u in enumerate(roots):
        for j in range(i + 1, len(roots)):
            v = roots[j]
            if vdot(u, v) == 1:
                tris.append(((0,0,0,0), u, v))
    sqs = []
    for i, u in enumerate(roots):
        for j in range(i + 1, len(roots)):
            v = roots[j]
            if vdot(u, v) == 0:
                sqs.append(((0,0,0,0), u, vadd(u, v), v))

    def mat_from_loops(loops, L_len):
        M = np.zeros((12, 12), dtype=np.complex128)
        for verts in loops:
            row = np.zeros(12, dtype=np.complex128)
            for k in range(L_len):
                v1 = verts[k]; v2 = verts[(k + 1) % L_len]
                e = vsub(v2, v1)
                if e in pos_idx:
                    row[pos_idx[e]] += np.exp(1j * np.dot(p, v1))
                else:
                    row[pos_idx[vneg(e)]] -= np.exp(1j * np.dot(p, v2))
            M += np.outer(np.conj(row), row)
        return M / L_len

    return mat_from_loops(tris, 3), mat_from_loops(sqs, 4)

def make_fig2():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.4), gridspec_kw={"width_ratios": [1.0, 1.35]})

    # Panel (a): Clean geometric schematic of regular tetrahedron T = {v0, v1, v2, v3} & Petrie 4-cycle
    ax1.axis("off")
    ax1.set_xlim(-1.35, 1.45)
    ax1.set_ylim(-1.18, 1.35)
    # 2D projection of a regular tetrahedron
    V = {
        0: np.array([-0.92, -0.52]),
        1: np.array([ 0.88, -0.58]),
        2: np.array([ 0.15,  0.92]),
        3: np.array([-0.08, -0.04]),
    }
    # Draw interior/diagonal edges first (dashed: non-Petrie chords (0,2) and (1,3))
    ax1.plot([V[0][0], V[2][0]], [V[0][1], V[2][1]], color="#888888", linestyle="--", linewidth=1.2, zorder=1)
    ax1.plot([V[1][0], V[3][0]], [V[1][1], V[3][1]], color="#888888", linestyle="--", linewidth=1.2, zorder=1)
    # Highlight Petrie 4-cycle: 0 -> 1 -> 2 -> 3 -> 0 (bold green arrows)
    pet_edges = [(0, 1), (1, 2), (2, 3), (3, 0)]
    for u, v in pet_edges:
        ax1.annotate(
            "", xy=V[v], xytext=V[u],
            arrowprops=dict(arrowstyle="-|>", color="#0b7a4b", lw=2.3, shrinkA=10, shrinkB=10, mutation_scale=13),
            zorder=3,
        )
    # Vertices
    vlabels = [
        (0, r"$v_0 = 0$", (-0.12, -0.17)),
        (1, r"$v_1 = (1,1,0,0)$", (0.04, -0.17)),
        (2, r"$v_2 = (1,0,1,0)$", (0.04, 0.10)),
        (3, r"$v_3 = (1,0,0,1)$", (-0.54, 0.08)),
    ]
    for idx, lbl, off in vlabels:
        ax1.scatter([V[idx][0]], [V[idx][1]], s=65, color="#1d3557", edgecolor="white", linewidth=1.0, zorder=4)
        ax1.text(V[idx][0] + off[0], V[idx][1] + off[1], lbl, fontsize=8.3, color="#1d3557", fontweight="bold")

    # Face labels and summary formula box
    ax1.text(-0.34, 0.30, r"$W_a$", fontsize=8.5, color="#555555", style="italic")
    ax1.text(0.32, 0.14, r"$W_b$", fontsize=8.5, color="#555555", style="italic")
    ax1.text(0.02, -0.40, r"$W_c$", fontsize=8.5, color="#555555", style="italic")
    box_txt = (
        r"$\mathbf{Spherical\ Bianchi:}\ W_a W_b W_c = U_{01} W_d U_{01}^{-1}$" + "\n"
        r"$P_1 = W_a W_b,\ \ P_2 = (W_b W_c)^{-1},\ \ P_3 = (W_c W_a)^{-1}$" + "\n"
        r"$\sum_{k=1}^3 S(P_k) - \sum_{f=1}^4 S(W_f) = \frac{1}{2}\mathrm{Tr}(X_a[X_b,X_c]) + O(a^7)$" + "\n"
        r"$\Rightarrow\ \Delta c_{F^3}^{\mathrm{comm}} = -\frac{1}{96}\quad (c_{F^3}^{\mathrm{tet}} = \frac{1}{96} - \frac{1}{96} = 0)$"
    )
    ax1.text(
        0.04, -0.96, box_txt, ha="center", va="center", fontsize=7.9,
        bbox=dict(boxstyle="round,pad=0.42", facecolor="#eef7f2", edgecolor="#0b7a4b", linewidth=0.9),
    )
    ax1.set_title("(a) Regular $D_4$ tetrahedron & Petrie Bianchi cancellation", pad=4)

    # Panel (b): Exact 4D BZ dispersion along high-symmetry path Gamma -> X -> M -> W -> Gamma
    roots, pos_roots = build_d4_pos_roots()
    # High-symmetry points in dual D4* BZ (p in R^4 for unscaled D4 roots |r|^2 = 2, period pi):
    # Gamma=(0,0,0,0), X=(pi/2,0,0,0), M=(pi/2,pi/2,0,0), W=(pi/2,pi/2,pi/2,0), K=(pi/2,pi/2,pi/2,pi/2)
    pts = [
        np.array([0.0, 0.0, 0.0, 0.0]),
        np.array([np.pi/2, 0.0, 0.0, 0.0]),
        np.array([np.pi/2, np.pi/2, 0.0, 0.0]),
        np.array([np.pi/2, np.pi/2, np.pi/2, 0.0]),
        np.array([0.0, 0.0, 0.0, 0.0]),
    ]
    pt_names = [r"$\Gamma$", r"$X$", r"$M$", r"$W$", r"$\Gamma$"]
    n_seg = 28
    path = []
    tick_pos = [0]
    for s in range(len(pts) - 1):
        for t in np.linspace(0, 1, n_seg, endpoint=(s == len(pts) - 2)):
            path.append((1 - t) * pts[s] + t * pts[s + 1])
        tick_pos.append(len(path) - 1)

    eigs_tet = []
    eigs_neg = []
    for p in path:
        Mt, Ms = compute_M_tri_and_sq(p, roots, pos_roots)
        # Normalize per unit continuum action:
        # P_tet has M_tet = 3 M_tri, c4_tet = 3 -> normalized M_tet / 3 = M_tri!
        # Wait: show exact normalized operator M_norm = M / c4 so continuum slope p^2 matches!
        # Check: at small p, M_tri(p) has acoustic eigenvalues ~ 2 * (p^2/2)? Let's divide by c4:
        #   TET: M_tet / 3 = M_tri (optical mass at Gamma = 12)
        #   K3 - (1/6) SQ: (M_tri - (1/6) M_sq) / (1 - 3/6) = 2 * (M_tri - (1/6) M_sq)
        ev_tet = np.linalg.eigvalsh(Mt)
        ev_neg = np.linalg.eigvalsh(2.0 * (Mt - (1.0/6.0) * Ms))
        eigs_tet.append(np.sort(ev_tet))
        eigs_neg.append(np.sort(ev_neg))
    eigs_tet = np.array(eigs_tet)
    eigs_neg = np.array(eigs_neg)

    xs = np.arange(len(path))
    # Plot 3 physical transverse acoustic branches (indices 1,2,3; index 0 is exact gauge zero mode)
    for k in range(1, 4):
        lbl = r"$P_{\mathrm{tet}}$ (and $K_3$): 3 acoustic modes" if k == 1 else None
        ax2.plot(xs, eigs_tet[:, k], color="#0b7a4b", linewidth=1.6, label=lbl)
    # Plot 8 optical branches (indices 4..11)
    for k in range(4, 12):
        lbl = r"$P_{\mathrm{tet}}$: 8 gapped optical modes ($M_0/c_4 = 12 P_{\mathrm{opt}}$)" if k == 4 else None
        ax2.plot(xs, eigs_tet[:, k], color="#2a6f97", linewidth=1.0, alpha=0.80, label=lbl)
    # Overlay lowest non-gauge mode & lowest optical mode of negative-weight w_sq = -1/6
    ax2.plot(xs, eigs_neg[:, 1], color="#c85a32", linestyle="--", linewidth=1.4, label=r"$K_3 - \frac{1}{6}\mathrm{sq}$: lowest acoustic mode (ghost-free)")
    ax2.plot(xs, eigs_neg[:, 4], color="#a03030", linestyle=":", linewidth=1.3, label=r"$K_3 - \frac{1}{6}\mathrm{sq}$: lowest optical mode")

    for tp in tick_pos[1:-1]:
        ax2.axvline(tp, color="#bbbbbb", linestyle="-", linewidth=0.7)
    ax2.set_xticks(tick_pos)
    ax2.set_xticklabels(pt_names)
    ax2.set_ylabel(r"Normalized Hessian eigenvalues $\lambda(p) / c_4$")
    ax2.set_title(r"(b) 4D Brillouin-zone spectrum: $M^{\mathrm{tet}}(p) \equiv 3 M^\triangle(p)$ (zero doublers)")
    ax2.set_ylim(-0.6, 26.5)
    ax2.grid(axis="y", linestyle=":", alpha=0.5)
    ax2.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=7.4)

    fig.tight_layout(pad=1.3)
    fig.savefig(os.path.join(OUT_DIR, "fig2_tetrahedral_bianchi_and_brillouin_zone.pdf"), bbox_inches="tight")
    plt.close(fig)

# ---------------------------------------------------------------------------
# FIGURE 3: Positive-Weight No-Go Curves & (w_sq, w_tet) Action Design Space
# ---------------------------------------------------------------------------
def make_fig3():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.3))

    # Panel (a): c_{F^3}^{comm}(w) for K3 + w*SQ vs K3 + w*P_tet
    w_sq = np.linspace(-0.22, 1.0, 400)
    cf3_sq = (1.0 + 6.0 * w_sq) / (96.0 * (1.0 + 3.0 * w_sq))
    w_tet = np.linspace(0.0, 1.0, 300)
    cf3_tet = 1.0 / (96.0 * (1.0 + 3.0 * w_tet))

    ax1.axhline(0.0, color="#222222", linewidth=0.8)
    ax1.axvline(0.0, color="#666666", linestyle=":", linewidth=0.8)
    ax1.axvspan(-0.25, 0.0, color="#fce8e6", alpha=0.45, label=r"Negative-weight region ($w < 0$, non-RP)")
    ax1.plot(w_sq, cf3_sq * 96, color="#c85a32", linewidth=2.0, label=r"$K_3 + w_{\mathrm{sq}}\,\mathrm{sq}$ (Seiler RP for $w_{\mathrm{sq}} \geq 0$; breaks RP for $w_{\mathrm{sq}}<0$)")
    ax1.plot(w_tet, cf3_tet * 96, color="#0b7a4b", linewidth=2.2, label=r"$K_3 + w_{\mathrm{tet}} P_{\mathrm{tet}}$ (zero-straddling OS-RP for $w_{\mathrm{tet}} \geq 0$)")

    # Mark distinguished points
    ax1.scatter([-1/6], [0.0], color="#c85a32", edgecolor="black", s=55, zorder=5)
    ax1.annotate(r"$w_{\mathrm{sq}} = -\frac{1}{6}$" + "\n" + r"($c_{F^3}=c_{\mathrm{EOM}}=0$)",
                 xy=(-1/6, 0.0), xytext=(-0.18, 0.65), fontsize=7.8, color="#a03030",
                 arrowprops=dict(arrowstyle="->", color="#a03030", lw=0.9))
    ax1.scatter([1/24], [(1 + 6/24)/(1 + 3/24)], color="#8d3b3b", marker="s", edgecolor="black", s=45, zorder=5)
    ax1.annotate(r"$w_{\mathrm{sq}} = \frac{1}{24}$ ($F^4$ iso)", xy=(1/24, 10/9), xytext=(0.18, 1.38),
                 fontsize=7.8, color="#8d3b3b", arrowprops=dict(arrowstyle="->", color="#8d3b3b", lw=0.9))
    ax1.scatter([1/6], [2/3], color="#0b7a4b", marker="D", edgecolor="black", s=50, zorder=5)
    ax1.annotate(r"$w_{\mathrm{tet}}^* = \frac{1}{6}$" + "\n" + r"(OS-RP + $F^4$ iso, $c_{F^3}=\frac{1}{144}$)",
                 xy=(1/6, 2/3), xytext=(0.30, 0.78), fontsize=7.8, color="#0b7a4b",
                 arrowprops=dict(arrowstyle="->", color="#0b7a4b", lw=0.9))
    ax1.annotate(r"$w_{\mathrm{tet}} \to \infty$ (pure $P_{\mathrm{tet}}$): $c_{F^3} \to 0$",
                 xy=(0.95, 0.26), xytext=(0.35, 0.14), fontsize=8.0, fontweight="bold", color="#0b7a4b",
                 arrowprops=dict(arrowstyle="->", color="#0b7a4b", lw=1.0))

    ax1.set_xlim(-0.23, 1.0)
    ax1.set_ylim(-0.35, 1.72)
    ax1.set_xlabel(r"Relative loop weight $w$ ($w_{\mathrm{sq}}$ or $w_{\mathrm{tet}}$)")
    ax1.set_ylabel(r"Normalized anomaly $96\,c_{F^3}^{\mathrm{comm}}(w)$")
    ax1.set_title(r"(a) Two-cell No-Go vs. positive OS-RP Petrie interpolation")
    ax1.grid(linestyle=":", alpha=0.5)
    ax1.legend(loc="lower right", frameon=True, framealpha=0.92, fontsize=7.4)

    # Panel (b): 2D simplex/normalized action design map (f_K3, f_SQ, f_TET) projected to (c_{F^3}, F^4 aniso)
    # Plot exact (96*c_{F^3}^{comm}, 64*aniso_F4_norm) for normalized actions (c4 = 1)!
    # Per unit c4:
    #   K3:  c4=1, 96*cF3 = 1,   aniso/c4 = +1/384 -> *384 = +1
    #   SQ:  c4=3, 96*cF3 = 2,   aniso/c4 = (-1/16)/3 = -1/48 -> *384 = -8
    #   TET: c4=3, 96*cF3 = 0,   aniso/c4 = (-1/64)/3 = -1/192 -> *384 = -2
    # Wait: convex hull of positive weights (alpha_K3, alpha_SQ, alpha_TET) with sum = 1 is a triangle in (96*cF3, 384*aniso/c4)!
    p_K3 = (1.0, 1.0)
    p_SQ = (2.0, -8.0)
    p_TET = (0.0, -2.0)
    tri_x = [p_K3[0], p_SQ[0], p_TET[0], p_K3[0]]
    tri_y = [p_K3[1], p_SQ[1], p_TET[1], p_K3[1]]
    ax2.fill(tri_x, tri_y, color="#dceef8", alpha=0.55, label=r"All positive mixtures $\alpha_\triangle K_3 + \alpha_{\mathrm{sq}}\,\mathrm{sq} + \alpha_{\mathrm{tet}} P_{\mathrm{tet}}$")
    ax2.plot([p_K3[0], p_TET[0]], [p_K3[1], p_TET[1]], color="#0b7a4b", linewidth=2.6, label=r"Zero-straddling OS-RP edge ($\alpha_{\mathrm{sq}} = 0$)")
    ax2.plot([p_K3[0], p_SQ[0]], [p_K3[1], p_SQ[1]], color="#c85a32", linewidth=1.6, linestyle="--", label=r"Cycle #1 planar edge ($\alpha_{\mathrm{tet}} = 0$)")
    ax2.plot([p_SQ[0], p_TET[0]], [p_SQ[1], p_TET[1]], color="#666666", linewidth=1.0, linestyle=":")

    ax2.axhline(0.0, color="#1d3557", linestyle="-.", linewidth=1.0, label=r"Exact $O(4)$-isotropic $F^4$ line")
    ax2.axvline(0.0, color="#0b7a4b", linestyle=":", linewidth=1.2)

    # Mark exact vertices & special points
    pts_plot = [
        (p_K3, "#2a6f97", "o", r"Pure $K_3$", (0.08, 0.35)),
        (p_SQ, "#c85a32", "s", r"Pure $\mathrm{sq}$", (-0.42, -0.15)),
        (p_TET, "#0b7a4b", "*", r"Pure $P_{\mathrm{tet}}$ (UNIQUE OS-RP, $c_{F^3}=0$)", (0.08, -2.55)),
        ((10/9, 0.0), "#8d3b3b", "s", r"$K_3 + \frac{1}{24}\mathrm{sq}$", (0.06, 0.55)),
        ((2/3, 0.0), "#0b7a4b", "D", r"$K_3 + \frac{1}{6}P_{\mathrm{tet}}$", (-0.58, 0.72)),
    ]
    for (px, py), col, mk, txt, off in pts_plot:
        sz = 115 if mk == "*" else 52
        ax2.scatter([px], [py], color=col, marker=mk, edgecolor="black", s=sz, zorder=6)
        ax2.text(px + off[0], py + off[1], txt, fontsize=7.9, color=col, fontweight=("bold" if mk == "*" else "normal"))

    ax2.set_xlim(-0.22, 2.25)
    ax2.set_ylim(-8.9, 2.4)
    ax2.set_xlabel(r"On-shell $O(a^2)$ anomaly $96\,c_{F^3}^{\mathrm{comm}}$")
    ax2.set_ylabel(r"Normalized $O(a^4)$ $F^4$ anisotropy $384\,\Delta_{F^4} / c_4$")
    ax2.set_title(r"(b) Convex hull of positive $(K_3, \mathrm{sq}, P_{\mathrm{tet}})$ actions")
    ax2.grid(linestyle=":", alpha=0.5)
    ax2.legend(loc="lower left", frameon=True, framealpha=0.92, fontsize=7.2)

    fig.tight_layout(pad=1.3)
    fig.savefig(os.path.join(OUT_DIR, "fig3_positive_nogo_and_phase_diagram.pdf"), bbox_inches="tight")
    plt.close(fig)

if __name__ == "__main__":
    make_fig1()
    make_fig2()
    make_fig3()
    print("Generated all 3 Type-42 vector PDF figures in", OUT_DIR)
