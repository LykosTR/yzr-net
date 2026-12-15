"""Weekly catalogue of ~1M stars around the Sun for the Cosmos browser.

Sources
  * ESA Gaia DR3 (the AIP mirror, else the ESA archive): position (epoch 2016.0), parallax, G, BP-RP, GSP-Phot Teff / logg /
    radius, FLAME radius / luminosity, Hipparcos cross-match.
    Selection: parallax_over_error > 10, parallax > 0.333 mas (closer than ~3 kpc), G < 11.5, fetched in 192 HEALPix sky
    chunks (source_id ranges; a chunk the server cancels or cuts short is split 4 ways); plus every star of G < 7.5 whatever
    its parallax (the naked-eye sky). Merged, cut to the TOP brightest in V (stars within NEAR_PC always stay).
  * HYG v4.1 (Hipparcos + Yale + Gliese, CC BY-SA 4.0): proper names, Bayer / Flamsteed / HD / HR / Gliese
    designations, spectral types, measured V magnitudes, and the brightest stars Gaia saturates on (Sirius, Vega, ...).
  * hip2_bright.csv.gz: parallaxes + errors of Hipparcos, the New Reduction (van Leeuwen 2007; ESA archive table
    public.hipparcos_newreduction, hp_mag < 8; a finished catalogue, so kept here): HYG carries no errors.
One star = one record: HYG and Gaia are matched one to one by position at epoch 2016.0 and brightness (Gaia's own Hipparcos
cross-match misses ~1,500 naked-eye stars); of two parallaxes the one with the smaller error is kept.
Brightness = Johnson V: HYG's measured V, else from G and BP-RP (Gaia DR3 documentation, Table 5.9).

Output (data/stars/out)
  index.txt.gz  line k (0-based) = star of rank k (brightest first): "<display>\\t<mag>\\t<aliases>"
                aliases = "|"-separated designations (α Ori, Alp Ori, alpha Ori, 58 Ori, HIP 27989, HD 39801, Gaia DR3 ...)
  st/<k>.json   shard k = ranks k*1000 .. k*1000+999: {"at": ms, "first": k*1000, "fields": [...], "rows": [...]}
                row = [gaia id (0 = Hipparcos-only), ra deg, dec deg (ICRS, epoch 2016.0), parallax mas, mag (G; V for src 1),
                       BP-RP, Teff K, radius Rsun, logg, luminosity Lsun, spectral type, src (0 Gaia, 1 Hipparcos/HYG), V]
Missing Teff / radius / luminosity are left null; the client derives them from colour and absolute magnitude.
  sky/0.bin, 1.bin, 2.bin  point cloud of every star, rank order (ranks 0..49999, 50000..249999, 250000..end), 16-byte
                little-endian records, record i == rank i: float32 x, y, z (parsec, ICRS cartesian from ra/dec/parallax),
                int16 absolute V magnitude*100 (clamped +-3000; 32767 = unknown: null mag or parallax <= 0, then x=y=z=0 if parallax unusable), uint16 Teff K (row Teff, else from BP-RP, else 5772)
  sky/meta.json {"at", "n", "tiers": cumulative ends [50000, 250000, n], "rec": 16, "fields", "band": "V", "epoch": 2016.0}"""
import csv, gzip, io, json, math, os, struct, sys, time, urllib.parse, urllib.request
import xml.etree.ElementTree as ET

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "out")
UA = {"User-Agent": "yzr-net-stars/1.0"}
# the ESA archive timed out from GitHub runners in 2026-11; the mirror's TAP was down from 2026-11-29 (HTTP 405): try both
TAPS = ["https://gaia.aip.de/tap", "https://gea.esac.esa.int/tap-server/tap"]
PLAIN = {TAPS[0]: "votable", TAPS[1]: "votable_plain"}   # each one's name for a VOTable with readable TABLEDATA
HYG = "https://raw.githubusercontent.com/astronexus/HYG-Database/main/hyg/CURRENT/hygdata_v41.csv"
TOP = int(os.environ.get("STARS_TOP", "1000000"))
MIN_ROWS = int(os.environ.get("STARS_MIN", "800000"))
MAX_PC = 3000.0
BRIGHT_V, BRIGHT_PC = 7.5, 10000.0    # the naked-eye sky is kept whole: its supergiants are seen from farther
# naked-eye stars whose parallax no catalogue has at 3 sigma (pc): the Hipparcos double-star note (beta Phe); Davies & Beasor
# 2020 (mu Cep); its association Cas OB5 (rho Cas); N. Smith 2006 (eta Car); interstellar Ca II, Megier et al. 2009 (HD 101205,
# HD 202214); Gaia DR2 (R CrB = HIP 77442); parallax 0.644 mas as quoted by secondary sources (Polis = HIP 89341); the rest
# Bailer-Jones et al. 2021, photogeometric
DIST_PC = {"HIP 5165": 56.7, "HIP 107259": 940.0, "HIP 117863": 2810.0, "HD 93308": 2350.0, "HIP 56769": 1690.0,
           "HIP 104642": 1032.0, "HIP 77442": 1313.0, "HIP 89341": 1553.0, "HIP 6242": 4172.0, "HIP 56201": 5506.0,
           "HIP 57175": 6174.0, "HIP 72000": 1951.0, "HIP 89440": 2966.0}
NEAR_PC = 25.0                        # the Sun's neighbours stay whatever their V (red dwarfs are faint in V)
EPOCH = 2016.0                        # every position (Gaia DR3's); HYG's are J2000
HIP2 = os.path.join(os.path.dirname(os.path.abspath(__file__)), "hip2_bright.csv.gz")
SHARD = 1000
ROW_FIELDS = ["id", "ra", "dec", "plx", "mag", "bprp", "teff", "R", "logg", "L", "sp", "src", "v"]
GREEK = {"Alp": "α", "Bet": "β", "Gam": "γ", "Del": "δ", "Eps": "ε", "Zet": "ζ", "Eta": "η", "The": "θ", "Iot": "ι",
         "Kap": "κ", "Lam": "λ", "Mu": "μ", "Nu": "ν", "Xi": "ξ", "Omi": "ο", "Pi": "π", "Rho": "ρ", "Sig": "σ",
         "Tau": "τ", "Ups": "υ", "Phi": "φ", "Chi": "χ", "Psi": "ψ", "Ome": "ω"}
GREEK_LONG = {"Alp": "alpha", "Bet": "beta", "Gam": "gamma", "Del": "delta", "Eps": "epsilon", "Zet": "zeta", "The": "theta",
              "Iot": "iota", "Kap": "kappa", "Lam": "lambda", "Omi": "omicron", "Sig": "sigma", "Ups": "upsilon", "Ome": "omega"}


def _f(x):
    if x in (None, "", "null", "NaN", "nan"):
        return None
    v = float(x)
    return None if math.isnan(v) else v


def _r(x, d):
    return None if x is None else round(x, d)


# ---------------------------------------------------------------- HYG
def hyg_names(r):
    """(display, aliases) for one HYG row. Pure; unit-tested."""
    al = []
    con = r.get("con") or ""
    bay = r.get("bayer") or ""
    bayer = ""
    if bay and con:
        base, _, sub = bay.partition("-")
        g = GREEK.get(base, base)
        bayer = g + (sub if sub else "") + " " + con
        al.append(base + sub + " " + con)
        if base in GREEK_LONG:
            al.append(GREEK_LONG[base] + sub + " " + con)
        al.insert(0, bayer)
    flam = r.get("flam") or ""
    if flam and con:
        al.append(flam + " " + con)
    for key, pre in (("hip", "HIP "), ("hd", "HD "), ("hr", "HR ")):
        if r.get(key):
            al.append(pre + r[key])
    if r.get("gl"):
        al.append(r["gl"])
    disp = r.get("proper") or bayer or (flam + " " + con if flam and con else "") or \
        ("HD " + r["hd"] if r.get("hd") else "HIP " + r["hip"] if r.get("hip") else r.get("gl") or "")
    return disp, al


def bv_teff(bv):
    """Ballesteros (2012) B-V -> Teff (K)."""
    if bv is None:
        return None
    bv = max(-0.35, min(2.2, bv))
    return 4600.0 * (1.0 / (0.92 * bv + 1.7) + 1.0 / (0.92 * bv + 0.62))


def bc_v(teff):
    """Torres (2010, after Flower 1996) bolometric correction BC_V(Teff)."""
    lt = math.log10(teff)
    if lt < 3.70:
        c = [-0.190537291496456e5, 0.155144866764412e5, -0.421278819301717e4, 0.381476328422343e3]
    elif lt < 3.90:
        c = [-0.370510203809015e5, 0.385672629965804e5, -0.150651486316025e5, 0.261724637119416e4, -0.170623810323864e3]
    else:
        c = [-0.118115450538963e6, 0.137145973583929e6, -0.636233812100225e5, 0.147412923562646e5, -0.170587278406872e4, 0.788731721804990e2]
    return sum(ci * lt ** i for i, ci in enumerate(c))


def v_minus_g(bprp):
    """Johnson V - G from BP-RP (Gaia DR3 documentation, Table 5.9: sigma 0.03 mag, -0.5 < BP-RP < 5). Pure."""
    c = max(-0.5, min(5.0, bprp))
    return 0.02704 - 0.01424 * c + 0.2156 * c * c - 0.01426 * c ** 3


def hyg_pos(r):
    """HYG position (deg) moved by its proper motion from J2000 to EPOCH. Pure."""
    ra, dec, dt = _f(r["ra"]) * 15.0, _f(r["dec"]), (EPOCH - 2000.0) / 3.6e6
    pa, pd = _f(r.get("pmra")) or 0.0, _f(r.get("pmdec")) or 0.0
    return (ra + pa * dt / max(math.cos(math.radians(dec)), 1e-6)) % 360.0, max(-90.0, min(90.0, dec + pd * dt))


def max_pc(v):
    return BRIGHT_PC if v is not None and v <= BRIGHT_V else MAX_PC


def hyg_row(r, plx=None):
    """HYG record -> catalogue row (src 1) or None when it has no usable distance (plx: one for a star HYG has none of)."""
    d = _f(r.get("dist"))
    if (not d or d <= 0 or d >= 100000) and plx and plx > 0:
        d = 1000.0 / plx
        r = dict(r, absmag="" if _f(r.get("mag")) is None else repr(_f(r["mag"]) - 5 * math.log10(d / 10)))
    mag, absmag, ci = _f(r.get("mag")), _f(r.get("absmag")), _f(r.get("ci"))
    if not d or d <= 0 or d >= 100000 or d > max_pc(mag):
        return None
    teff = bv_teff(ci)
    L = R = None
    if teff and absmag is not None:
        L = 10 ** (0.4 * (4.74 - (absmag + bc_v(teff))))
        R = math.sqrt(L) * (5772.0 / teff) ** 2
    bprp = None if ci is None else 1.3 * ci - 0.06   # rough B-V -> BP-RP, only used as a colour fallback
    ra, dec = hyg_pos(r)
    return [0, _r(ra, 6), _r(dec, 6), _r(1000.0 / d, 4), _r(mag, 3), _r(bprp, 3),
            _r(teff, 0), _r(R, 3), None, _r(L, 4), (r.get("spect") or None), 1, _r(mag, 3)]


class Hyg:
    """One HYG star. row = None: no usable distance."""
    __slots__ = ("disp", "al", "sp", "hip", "v", "bprp", "ra", "dec", "plx", "err", "row")

    def __init__(self, r, hip2):
        self.disp, self.al = hyg_names(r)
        self.sp = r.get("spect") or None
        self.hip = int(r["hip"]) if r.get("hip") else None
        self.v, ci = _f(r.get("mag")), _f(r.get("ci"))
        self.bprp = None if ci is None else 1.3 * ci - 0.06
        self.ra, self.dec = hyg_pos(r)
        plx, err = hip2.get(self.hip, (None, None))
        pc = DIST_PC.get("HIP %s" % r.get("hip")) or DIST_PC.get("HD %s" % r.get("hd"))
        if pc:
            plx, err = 1000.0 / pc, 0.0
        self.row = hyg_row(r, plx if plx and plx > MIN_SN * err else None)
        self.plx, self.err = (plx, err or None) if plx else (self.row[3] if self.row else None, None)


def load_hip2(path=HIP2):
    """hip -> (parallax, error) mas."""
    with gzip.open(path, "rt") as f:
        return {int(r["hip"]): (float(r["plx"]), float(r["e_plx"])) for r in csv.DictReader(f)}


def load_hyg(text, hip2=None):
    """-> every HYG star but the Sun."""
    return [Hyg(r, hip2 or {}) for r in csv.DictReader(io.StringIO(text)) if r.get("id") != "0"]


# ---------------------------------------------------------------- Gaia
MIN_SN = 3.0                          # a bright star's parallax over its error: below, it gives no distance


def parse_gaia(records):
    """Gaia records (dicts, or CSV text) -> {source id: (row, hip or None, parallax error or None)}. A row whose parallax
    is None had no usable one. Pure; unit-tested."""
    out = {}
    if isinstance(records, str):
        records = csv.DictReader(io.StringIO(records))
    for r in records:
        ra, dec, plx, g = _f(r["ra"]), _f(r["dec"]), _f(r["parallax"]), _f(r["phot_g_mean_mag"])
        if None in (ra, dec, g):
            continue
        rad = _f(r.get("radius_flame")) or _f(r.get("radius_gspphot"))
        hip, c, err = _f(r.get("hip")), _f(r["bp_rp"]), _f(r.get("parallax_error"))
        if plx is not None and (plx <= 0 or (err and plx < MIN_SN * err)):
            plx = None
        v = None if c is None else g + v_minus_g(c)
        out[int(r["source_id"])] = ([int(r["source_id"]), _r(ra, 6), _r(dec, 6), _r(plx, 4), _r(g, 3), _r(c, 3),
                                     _r(_f(r["teff_gspphot"]), 0), _r(rad, 3), _r(_f(r["logg_gspphot"]), 2),
                                     _r(_f(r["lum_flame"]), 4), None, 0, _r(v, 3)], int(hip) if hip else None, err)
    return out


# ---------------------------------------------------------------- one star, one record
ARCSEC = math.pi / 648000
PAIR_AS = 5.0                         # Hipparcos measured closer pairs as one star: their light is in one V
GHOST_AS = 1.5                        # (Gaia's double records: zeta Her)
SATURATED_V = 4.0
NEAR_AS = 60.0                        # the Gliese-only stars' positions are coarse: there the parallax must agree too


def _vec(ra, dec):
    ra, dec = math.radians(ra), math.radians(dec)
    return math.cos(dec) * math.cos(ra), math.cos(dec) * math.sin(ra), math.sin(dec)


def _finder(vecs):
    """-> f(v, arcsec <= NEAR_AS): [(separation in arcsec, index)], nearest first."""
    cell = NEAR_AS * ARCSEC
    grid = {}
    for j, v in enumerate(vecs):
        grid.setdefault((int(v[0] // cell), int(v[1] // cell), int(v[2] // cell)), []).append(j)

    def near(v, limit):
        k = [int(x // cell) for x in v]
        out = []
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    for j in grid.get((k[0] + dx, k[1] + dy, k[2] + dz), ()):
                        sep = math.dist(v, vecs[j]) / ARCSEC
                        if sep < limit:
                            out.append((sep, j))
        return sorted(out)
    return near


def _sum_mag(mags):
    return -2.5 * math.log10(sum(10 ** (-0.4 * m) for m in mags))


def hyg_unique(hyg):
    """HYG without its own doubles: a Gliese entry next to a Hipparcos star with the same light (HD 120237 twice), or
    Gliese's components whose sum the Hipparcos star already is. Pure."""
    near = _finder([_vec(h.ra, h.dec) for h in hyg])
    drop = set()
    for i, h in enumerate(hyg):
        if h.hip is None or h.v is None:
            continue
        mates = [j for _, j in near(_vec(h.ra, h.dec), PAIR_AS) if hyg[j].hip is None and hyg[j].v is not None]
        same = [j for j in mates if abs(hyg[j].v - h.v) < 0.1]
        if same:
            drop.update(same)
            h.al += [a for j in same for a in [hyg[j].disp] + hyg[j].al if a not in h.al and a != h.disp]
        elif len(mates) > 1 and abs(_sum_mag([hyg[j].v for j in mates]) - h.v) < 0.1:
            drop.update(mates)
    return [h for i, h in enumerate(hyg) if i not in drop]


def match(gaia, hyg):
    """-> {hyg index: gaia index}, one to one, and {hyg index: [gaia indices within PAIR_AS]}. Pure.
    gaia = [(row, hip, error)]. A pair of catalogue entries is one star when Gaia's own cross-match says so or the places
    agree, and their V do (the star's alone, or with its close neighbours' that Hipparcos saw as one)."""
    vecs = [_vec(g[0][1], g[0][2]) for g in gaia]
    near_gaia = _finder(vecs)
    by_hip = {g[1]: j for j, g in enumerate(gaia) if g[1]}
    cands, close = [], {}
    for i, h in enumerate(hyg):
        if h.v is None:
            continue
        near = near_gaia(_vec(h.ra, h.dec), NEAR_AS)
        pair = [j for sep, j in near if sep < PAIR_AS and gaia[j][0][12] is not None]
        close[i] = [j for sep, j in near if sep < PAIR_AS]
        both = _sum_mag([gaia[j][0][12] for j in pair]) if pair else None
        for sep, j in near:
            row = gaia[j][0]
            gv = row[12] if row[12] is not None else row[4]
            dv = abs(gv - h.v)
            if sep < PAIR_AS and both is not None:
                dv = min(dv, abs(both - h.v) + 0.1)
            off = abs(row[3] - h.plx) / h.plx if row[3] and h.plx and h.plx > 10 else 9.0
            linked = h.hip is not None and by_hip.get(h.hip) == j
            mira = sep < 0.5 and dv < 4 and (row[5] or 0) > 2.5    # a red variable caught at another phase
            ok = (linked and dv < 3) or mira or (sep < 0.5 and dv < 1.5) or (sep < PAIR_AS and dv < 1.0) or (off < 0.1 and dv < 0.7)
            if h.hip is None:                      # a coarse Gliese place, a coarse Gliese distance
                ok = ok or (sep < 2 * PAIR_AS and dv < 0.4) or (off < 0.2 and dv < 0.5)
            if ok:                                 # (Gaia's link can name the fainter star of a pair: zeta Her)
                cands.append((sep + 2 * abs(gv - h.v) - (1 if linked else 0), i, j))
    cands.sort()
    out, used = {}, set()
    for _, i, j in cands:
        if i not in out and j not in used:
            out[i] = j
            used.add(j)
    return out, close


def merge(gaia, hyg):
    """Gaia {id: (row, hip, error)} + HYG stars -> list of (display, aliases, row), brightest (V) first."""
    gaia = list(gaia.values())
    hyg = hyg_unique(hyg)
    pairs, close = match(gaia, hyg)
    owner = {j: i for i, j in pairs.items()}
    ghosts = set()
    second = {}                                    # the brightest unnamed companion: its star's name + " B"
    for i, j in pairs.items():                     # its V, its distance
        row, _, err = gaia[j]
        h = hyg[i]
        # its colour: Gaia's BP and RP saturate on the brightest (Mizar, A2 V, came out at 6,700 K): the measured B-V there
        if h.bprp is not None and (row[5] is None or h.v < SATURATED_V):
            row[5] = _r(h.bprp, 3)
            row[6] = h.row[6] if h.row else row[6]
        # is the light of its close neighbours in this star's V?
        mates = [k for k in close[i] if k != j and k not in owner]
        alone = row[12]
        lit = [gaia[k][0][12] for k in close[i] if k != j and gaia[k][0][12] is not None]
        if not (alone is not None and lit and abs(_sum_mag([alone] + lit) - h.v) < abs(alone - h.v)):
            row[12] = h.v
            # a neighbour this bright and this close would have been in Hipparcos' V: Gaia's double record of one star
            v0 = _vec(row[1], row[2])
            false = [k for k in mates if math.dist(v0, _vec(gaia[k][0][1], gaia[k][0][2])) < GHOST_AS * ARCSEC
                     and (gaia[k][0][12] or gaia[k][0][4]) < h.v + 1.0]
            ghosts.update(false)
            mates = [k for k in mates if k not in ghosts]
        use_hip = h.plx and (row[3] is None or (h.err and err and h.err < err)) and (not h.err or h.plx > MIN_SN * h.err)
        if use_hip:
            row[3], row[7], row[9] = _r(h.plx, 4), None, None      # radius and luminosity followed the other distance
        for k in mates:                            # a companion without a parallax of its own: this star's
            if gaia[k][0][3] is None:
                gaia[k][0][3] = row[3]
        mates = [k for k in mates if row[3] and abs(gaia[k][0][3] / row[3] - 1) < 0.2]
        if mates and h.disp:
            second[min(mates, key=lambda k: gaia[k][0][4])] = h.disp + " B"
    hips = {h.hip for h in hyg if h.hip}
    stars = []
    for j, (row, hip, err) in enumerate(gaia):
        h = hyg[owner[j]] if j in owner else None
        if j in ghosts or row[3] is None or row[3] < 1000.0 / max_pc(row[12]):
            continue
        if row[12] is None:                        # no colour: a Sun-like star's
            row[12] = _r(row[4] + v_minus_g(0.82), 3)
        name = "Gaia DR3 %d" % row[0]
        if h:
            row[10] = h.sp
            stars.append((h.disp or name, h.al + [name], row))
        elif j in second:
            stars.append((second[j], [name], row))
        elif hip and hip not in hips:
            stars.append(("HIP %d" % hip, ["HIP %d" % hip, name], row))
        else:
            stars.append((name, [name], row))
    near_gaia = _finder([_vec(g[0][1], g[0][2]) for g in gaia])
    for i, h in enumerate(hyg):
        if h.row is None or (i in pairs and gaia[pairs[i]][0][3] is not None):
            continue
        # a Gliese entry left over beside a Gaia star of its light and distance: that star again (Gaia has every such star)
        if h.hip is None and h.v is not None and h.v < G_LIMIT and any(
                j not in ghosts and gaia[j][0][3] and gaia[j][0][12] is not None and abs(gaia[j][0][12] - h.v) < 0.45
                and abs(gaia[j][0][3] / h.row[3] - 1) < 0.2 for _, j in near_gaia(_vec(h.ra, h.dec), NEAR_AS)):
            continue
        stars.append((h.disp, h.al, h.row))
    stars.sort(key=lambda s: (s[2][12] if s[2][12] is not None else 99))
    if len(stars) > TOP:
        near = [s for s in stars[TOP:] if s[2][3] > 1000.0 / NEAR_PC]
        stars = stars[:TOP - len(near)] + near
    return stars


def build(stars, at=0):
    lines = []
    for disp, al, row in stars:
        a = [x for x in al if x.lower() != disp.lower()]
        lines.append("%s\t%s\t%s" % (disp, "" if row[12] is None else "%g" % row[12], "|".join(a)))
    shards = {}
    for k in range(0, len(stars), SHARD):
        shards[k // SHARD] = {"at": at, "first": k, "fields": ROW_FIELDS, "rows": [s[2] for s in stars[k:k + SHARD]]}
    return "\n".join(lines), shards


# ---------------------------------------------------------------- sky (binary point cloud)
SKY_TIERS = [50000, 250000]           # rank bounds of sky/0.bin and sky/1.bin; sky/2.bin holds the rest
SKY_REC = 16
SKY_UNKNOWN = 32767


def teff_bprp(c):
    """Python port of the client's srStarTeffBpRp (Gaia BP-RP -> Teff K). Pure."""
    if c is None or not math.isfinite(c):
        return None
    c = max(-0.6, min(5.0, c))
    if c < 0.2:
        tc = [-0.6, -0.5, -0.4, -0.3, -0.2, -0.1, 0.0, 0.2]
        tt = [40000, 40000, 30000, 22000, 16000, 12500, 9700, 8495]
        for i in range(1, len(tc)):
            if c <= tc[i]:
                f = (c - tc[i - 1]) / (tc[i] - tc[i - 1])
                return math.exp(math.log(tt[i - 1]) + f * (math.log(tt[i]) - math.log(tt[i - 1])))
    if c > 2.0:
        return max(2300.0, 3550.0 - 420.0 * (c - 2.0))
    th = 0.4929 + 0.5092 * c - 0.0353 * c * c
    return 5040.0 / th


def sky_record(row):
    """One 16-byte record: f32 x,y,z (pc, ICRS), i16 absolute V*100 (32767 unknown), u16 Teff K. Pure."""
    ra, dec, plx, mag, bprp, teff = row[1], row[2], row[3], row[12], row[5], row[6]
    t = teff if teff else (teff_bprp(bprp) or 5772.0)
    t = int(round(max(1500.0, min(65000.0, t))))
    if plx is None or ra is None or dec is None or plx <= 0:
        return struct.pack("<fffhH", 0.0, 0.0, 0.0, SKY_UNKNOWN, t)
    d = 1000.0 / plx
    ra, dec = math.radians(ra), math.radians(dec)
    cd = d * math.cos(dec)
    if mag is None:
        am = SKY_UNKNOWN
    else:
        am = int(round(max(-30.0, min(30.0, mag - 5.0 * math.log10(d / 10.0))) * 100))
    return struct.pack("<fffhH", cd * math.cos(ra), cd * math.sin(ra), d * math.sin(dec), am, t)


def build_sky(stars, at=0):
    """-> (tiers, meta): tiers = list of bytes (rank slices SKY_TIERS), one record per star in rank order. Pure."""
    n = len(stars)
    bounds, prev = [], 0
    for b in list(SKY_TIERS) + [n]:
        prev = max(prev, min(b, n))
        bounds.append(prev)
    tiers, lo = [], 0
    for hi in bounds:
        tiers.append(b"".join(sky_record(s[2]) for s in stars[lo:hi]))
        lo = hi
    meta = {"at": at, "n": n, "tiers": bounds, "rec": SKY_REC,
            "fields": "f32 x,y,z pc ICRS; i16 absmag*100 (32767 unknown); u16 teff K", "band": "V", "epoch": EPOCH}
    return tiers, meta


# ---------------------------------------------------------------- network
CHUNK_LEVEL = 2                       # HEALPix level of the sky chunks: 12 * 4**2 = 192 queries
MAX_SPLIT = 4                         # a chunk the server cancels (statement timeout) is split 4 ways, down to level 6
G_LIMIT = 11.5                        # ~1.3M candidates (measured: G<13 gives ~4.5M); the TOP brightest are kept after the merge
VO = "{http://www.ivoa.net/xml/VOTable/v1.3}"


def http(req, timeout=300, tries=4):
    for k in range(tries):
        try:
            return urllib.request.urlopen(req, timeout=timeout).read()
        except urllib.error.HTTPError as e:
            print("retry", k, e.code, e.read()[:160])
        except Exception as e:
            print("retry", k, str(e)[:120])
        time.sleep(5 + 15 * k)
    return None


def votable_rows(xml):
    """VOTable TABLEDATA -> list of dicts (empty cells = ''). Pure; unit-tested."""
    root = ET.fromstring(xml)
    for info in root.iter(VO + "INFO"):
        if info.attrib.get("name") == "QUERY_STATUS" and info.attrib.get("value") == "ERROR":
            raise RuntimeError("TAP error: %s" % (info.text or "")[:300])
        if info.attrib.get("name") == "QUERY_STATUS" and info.attrib.get("value") == "OVERFLOW":
            raise RuntimeError("TAP: cut at the server's row limit")
    names = [f.attrib["name"] for f in root.iter(VO + "FIELD")]
    out = []
    for tr in root.iter(VO + "TR"):
        out.append({n: (td.text or "") for n, td in zip(names, tr.findall(VO + "TD"))})
    return out


QUERY_CHUNK = (
    "SELECT g.source_id, g.ra, g.dec, g.parallax, g.parallax_error, g.phot_g_mean_mag, g.bp_rp, "
    "a.teff_gspphot, a.radius_gspphot, a.logg_gspphot, a.radius_flame, a.lum_flame, h.original_ext_source_id AS hip "
    "FROM gaiadr3.gaia_source AS g "
    "LEFT OUTER JOIN gaiadr3.astrophysical_parameters AS a ON a.source_id = g.source_id "
    "LEFT OUTER JOIN gaiadr3.hipparcos2_best_neighbour AS h ON h.source_id = g.source_id "
    "WHERE g.source_id BETWEEN %d AND %d AND g.phot_g_mean_mag < %g"
)
G_BRIGHT = 7.5                        # every star brighter, with or without a good parallax


def range_query(lo, hi, bright=False):
    if bright:
        return QUERY_CHUNK % (lo, hi, G_BRIGHT)
    return QUERY_CHUNK % (lo, hi, G_LIMIT) + " AND g.parallax_over_error > 10 AND g.parallax > 0.333"


def chunk_range(pix, level=CHUNK_LEVEL):
    span = 2 ** 35 * 4 ** (12 - level)
    return pix * span, (pix + 1) * span - 1


def chunk_query(pix):
    return range_query(*chunk_range(pix))


def fetch_range(base, lo, hi, depth=0, bright=False):
    """One sky range; when the server keeps cancelling it, split it in 4 and recurse."""
    body = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": PLAIN[base], "QUERY": range_query(lo, hi, bright)}).encode()
    for k in range(2 if depth < MAX_SPLIT else 5):
        b = http(urllib.request.Request(base + "/sync", data=body, headers=UA), 600, tries=1)
        if b:
            try:
                return votable_rows(b)
            except Exception as e:
                print("range", lo, "bad answer", str(e)[:120])
        time.sleep(5 + 15 * k)
    if depth >= MAX_SPLIT:
        raise RuntimeError("range %d..%d failed" % (lo, hi))
    q = (hi - lo + 1) // 4
    print("split", lo, "depth", depth + 1, flush=True)
    out = []
    for j in range(4):
        out.extend(fetch_range(base, lo + j * q, (lo + (j + 1) * q - 1) if j < 3 else hi, depth + 1, bright))
    return out


def fetch_gaia():
    from concurrent.futures import ThreadPoolExecutor
    n = 12 * 4 ** CHUNK_LEVEL
    for base in TAPS:
        try:
            t, rows = time.time(), []
            body = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": PLAIN[base], "QUERY":
                                           "SELECT TOP 1 source_id FROM gaiadr3.gaia_source"}).encode()
            b = http(urllib.request.Request(base + "/sync", data=body, headers=UA), 120, tries=2)
            if not b or len(votable_rows(b)) != 1:
                raise RuntimeError("no answer to a one-row query")
            with ThreadPoolExecutor(3) as ex:
                for part in ex.map(lambda p: fetch_range(base, *chunk_range(p, 0), bright=True), range(12)):
                    rows.extend(part)
                print("bright", len(rows), "%.0fs" % (time.time() - t), flush=True)
                for pix, part in enumerate(ex.map(lambda p: fetch_range(base, *chunk_range(p)), range(n))):
                    rows.extend(part)
                    if pix % 16 == 15:
                        print("chunks %d/%d rows %d %.0fs" % (pix + 1, n, len(rows), time.time() - t), flush=True)
            print("gaia from", base, "%.0fs" % (time.time() - t), len(rows), "rows")
            return rows
        except Exception as e:
            print("TAP failed", base, str(e)[:300])
    sys.exit("no Gaia TAP service answered")


def main():
    t0 = time.time()
    hy = http(urllib.request.Request(HYG, headers=UA), 300)
    if not hy:
        sys.exit("HYG download failed")
    hyg = load_hyg(hy.decode("utf-8", "replace"), load_hip2())
    gaia = parse_gaia(fetch_gaia())
    stars = merge(gaia, hyg)
    print("gaia rows", len(gaia), "hyg", len(hyg), "merged", len(stars))
    print("V <=", {m: sum(1 for s in stars if s[2][12] is not None and s[2][12] <= m) for m in (3, 5, 6, 6.5, 7)})
    if len(stars) < MIN_ROWS:
        sys.exit("only %d stars, refusing to publish" % len(stars))
    idx, shards = build(stars, int(time.time() * 1000))
    os.makedirs(os.path.join(OUT, "st"), exist_ok=True)
    with open(os.path.join(OUT, "index.txt.gz"), "wb") as f:
        f.write(gzip.compress(idx.encode("utf-8"), 9, mtime=0))
    for k, sh in shards.items():
        with open(os.path.join(OUT, "st", "%d.json" % k), "w", encoding="utf-8") as f:
            json.dump(sh, f, separators=(",", ":"), ensure_ascii=False)
    tiers, meta = build_sky(stars, int(time.time() * 1000))
    os.makedirs(os.path.join(OUT, "sky"), exist_ok=True)
    for k, b in enumerate(tiers):
        with open(os.path.join(OUT, "sky", "%d.bin" % k), "wb") as f:
            f.write(b)
    with open(os.path.join(OUT, "sky", "meta.json"), "w", encoding="utf-8") as f:
        json.dump(meta, f, separators=(",", ":"))
    print("ok stars=%d shards=%d index=%d bytes in %.0fs" % (len(stars), len(shards), os.path.getsize(os.path.join(OUT, "index.txt.gz")), time.time() - t0))


if __name__ == "__main__":
    main()
