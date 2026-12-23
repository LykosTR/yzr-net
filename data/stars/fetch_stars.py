"""Weekly catalogue of ~1M stars around the Sun for the Cosmos browser.

Sources
  * ESA Gaia DR3 (the AIP mirror, else the ESA archive): position (epoch 2016.0), parallax, G, BP-RP, GSP-Phot Teff / logg /
    radius, FLAME radius / luminosity, Hipparcos cross-match.
    Selection: parallax_over_error > 10, parallax > 0.333 mas (closer than ~3 kpc), G < 11.5, fetched in 192 HEALPix sky
    chunks (source_id ranges; a chunk the server cancels or cuts short is split 4 ways); plus every star of G < 7.5 whatever
    its parallax (the naked-eye sky). Merged, cut to the TOP brightest in V (stars within NEAR_PC and the Gliese catalogue's always stay).
  * HYG v4.1 (Hipparcos + Yale + Gliese, CC BY-SA 4.0): proper names, Bayer / Flamsteed / HD / HR / Gliese
    designations, spectral types, measured V magnitudes, and the brightest stars Gaia saturates on (Sirius, Vega, ...).
  * hip2_bright.csv.gz: parallaxes + errors of Hipparcos, the New Reduction (van Leeuwen 2007; ESA archive table
    public.hipparcos_newreduction, hp_mag < 8; a finished catalogue, so kept here): HYG carries no errors.
  * dr4.bin.gz: the parallaxes of Gaia DR4 (2026-12) and their errors, for the stars of this feed that it measures better than DR3
    (tools/stars/feed_dr4.py says which, and the format), by DR3 source id; the error times 3 where Gaia's fit is poor.
  * dr4_hyg.csv.gz: HYG's stars DR3 has no usable row for, as DR4 has them (place, parallax, colour: the Gliese catalogue's places
    are up to an arcminute off), and the own V of the stars whose Hipparcos V holds a close neighbour's light.
  * dust_column.bin.gz: all the dust along each line of sight (Schlegel, Finkbeiner & Davis 1998, E(B-V) x 2.742: Schlafly &
    Finkbeiner 2011), the largest A_V of each 1 deg cell: uint16 little-endian A_V * 100, 180 rows (galactic latitude from +89.5
    down) x 360 columns (longitude from 0.5 up). No star stands behind more dust than its sight line holds.
  * dust_map.bin.gz: the dust in front of a star, A_V by direction (nside 128) and distance (43 to 5.2 kpc): the site's own map
    (tools/dust, tools/stars/feed_dust.py), from Edenhofer et al. 2024, Vergely et al. 2022, Marshall et al. 2006 and the
    total columns, on the scale of 5.4 M stars with spectra.
One star = one record: HYG and Gaia are matched one to one by position at epoch 2016.0 and brightness (Gaia's own Hipparcos
cross-match misses ~1,500 naked-eye stars); of the parallaxes (DR3, DR4, Hipparcos) the one with the smallest error is kept.
Brightness = Johnson V: HYG's measured V, else from G and BP-RP (Gaia DR3 documentation, Table 5.9).

Output (data/stars/out)
  index.txt.gz  line k (0-based) = star of rank k (brightest first): "<display>\\t<mag>\\t<aliases>"
                aliases = "|"-separated designations (α Ori, Alp Ori, alpha Ori, 58 Ori, HIP 27989, HD 39801, Gaia DR3 ...)
  st/<k>.json   shard k = ranks k*1000 .. k*1000+999: {"at": ms, "first": k*1000, "fields": [...], "rows": [...]}
                row = [gaia id (0 = Hipparcos-only), ra deg, dec deg (ICRS, epoch 2016.0), parallax mas, mag (G; V for src 1),
                       BP-RP, Teff K, radius Rsun, logg, luminosity Lsun, spectral type, src (0 Gaia, 1 Hipparcos/HYG), V,
                       tsrc (where Teff comes from: TSRC below), A_V (mag, the dust between the Sun and the star: dust_av)]
Missing radius / luminosity are left null, Teff where the client's own colour relation gives it.
Teff: GSP-Phot's (else the colour's), unless the star's spectral type, Gaia's ESP-HS class / hot-star Teff or its GSP-Spec
contradict it (settle_teff): GSP-Phot takes M giants for dusty B stars, and Be stars for O stars. One that needs more dust than
there is becomes the colour's behind that dust (less_dust): GSP-Phot makes many bright red giants 300-700 K too warm.
Then the dust map (with_dust): a Teff that was only the colour's is the colour's behind the map's dust; GSP-Phot's and the map's
dust, each with its error, are brought together in one Teff and A_V that give the colour seen.
  sky/0.bin, 1.bin, 2.bin  point cloud of every star, rank order (ranks 0..49999, 50000..249999, 250000..end), 16-byte
                little-endian records, record i == rank i: float32 x, y, z (parsec, ICRS cartesian from ra/dec/parallax),
                int16 absolute V magnitude*100 (clamped +-3000; 32767 = unknown: null mag or parallax <= 0, then x=y=z=0 if parallax unusable), uint16 Teff K (row Teff, else from BP-RP; 0 = unknown)
  sky/av.bin    the dust of every star, rank order: uint16 little-endian A_V * 100 (0 = none). absolute V in the records above holds this dust; without it: that - A_V
  sky/meta.json {"at", "n", "tiers": cumulative ends [50000, 250000, n], "rec": 16, "fields", "band": "V", "epoch": 2016.0,
                "av": the dust file's format, "tsrc": {source: stars}, "dusty": stars with A_V > 0}"""
import csv, functools, gzip, io, json, math, os, re, struct, sys, time, urllib.parse, urllib.request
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
BRIGHT_V, BRIGHT_PC = 7.5, 10000.0    # the naked-eye sky is kept whole, and the stars with a name: supergiants are seen from farther
# naked-eye stars whose parallax neither Hipparcos nor DR3 has at 3 sigma (pc; where DR4 has it, DR4's holds): the Hipparcos
# double-star note (beta Phe); its association Cas OB5 (rho Cas); N. Smith 2006 (eta Car); interstellar Ca II, Megier et al. 2009
# (HD 101205, HD 202214); Gaia DR2 (R CrB = HIP 77442); parallax 0.644 mas as quoted by secondary sources (Polis = HIP 89341);
# the rest Bailer-Jones et al. 2021, photogeometric
DIST_PC = {"HIP 5165": 56.7, "HIP 117863": 2810.0, "HD 93308": 2350.0, "HIP 56769": 1690.0,
           "HIP 104642": 1032.0, "HIP 77442": 1313.0, "HIP 89341": 1553.0, "HIP 6242": 4172.0, "HIP 56201": 5506.0,
           "HIP 72000": 1951.0, "HIP 89440": 2966.0}
# the same, over a Gaia parallax that is no help (3-4 sigma, RUWE high): the yellow hypergiants' stellar groups (arXiv
# 2602.02449, Table 1): RW Cep (Berkeley 94), V810 Cen, HR 5171 A; mu Cep by its cluster (Davies & Beasor 2020): its boiling disc is
# wider than its parallax, DR4's 1,280 pc would make it 1,940 R_sun, larger than any star known
# Then DR4's fits of stars too close to another one, which no star of their type can be at: 103 Tau and HD 192685 (DR3's parallaxes),
# HD 104747 (Hipparcos; DR4 has it at 2.8 pc), HD 52721 (its companion's DR4 parallax, the distance of its cluster CMa R1)
DIST_PC_OVER = {"HIP 107259": 940.0, "HIP 110504": 3921.0, "HIP 57175": 2330.0, "HIP 67261": 2953.0,
                "HD 32990": 474.0, "HD 192685": 176.0, "HD 104747": 46.0, "HD 52721": 1167.0}
# temperatures no catalogue column has right: eta Car (its wind's photosphere, tau 2/3: Hillier et al. 2006), RW Cep (Anugu et al.
# 2023), V810 Cen (Kienzle et al. 1998), HR 5171 A (Wittkowski et al. 2017), Sirius B (Sirius A's light in its colour: Bond et al. 2017)
TEFF_K = {"Gl 244B": 25370, "HD 93308": 9210, "HIP 110504": 4200, "HIP 57175": 5970, "HIP 67261": 4290}
NEAR_PC = 25.0                        # the Sun's neighbours stay whatever their V (red dwarfs are faint in V)
GLIESE = re.compile(r"(Gl|GJ|NN|Wo) \d")  # the names of the near stars' catalogue: they stay too, though some prove to be farther
EPOCH = 2016.0                        # every position (Gaia DR3's); HYG's are J2000
HIP2 = os.path.join(os.path.dirname(os.path.abspath(__file__)), "hip2_bright.csv.gz")
DUST = os.path.join(os.path.dirname(os.path.abspath(__file__)), "dust_column.bin.gz")
DR4 = os.path.join(os.path.dirname(os.path.abspath(__file__)), "dr4.bin.gz")
DR4_HYG = os.path.join(os.path.dirname(os.path.abspath(__file__)), "dr4_hyg.csv.gz")
DUST3D = os.path.join(os.path.dirname(os.path.abspath(__file__)), "dust_map.bin.gz")
SHARD = 1000
ROW_FIELDS = ["id", "ra", "dec", "plx", "mag", "bprp", "teff", "R", "logg", "L", "sp", "src", "v", "tsrc", "av"]
TSRC = ["unknown", "gsp-phot", "colour", "spectral type", "esp-hs", "gsp-spec", "paper", "brightness", "colour, dust map"]   # tsrc = the index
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


# B-V -> Teff up to the Sun's: Pecaut & Mamajek 2013 (v2022.04.16). (Ballesteros' formula is a black body's: 13,600 K for a B2.5 of 18,500)
T_BV = [(-0.312, 33300), (-0.301, 31400), (-0.289, 29000), (-0.278, 26000), (-0.252, 24500), (-0.215, 20600), (-0.198, 18500), (-0.178, 17000),
        (-0.165, 16400), (-0.156, 15700), (-0.14, 14500), (-0.128, 14000), (-0.109, 12300), (-0.07, 10700), (-0.05, 10400), (0.0, 9700), (0.035, 9300),
        (0.07, 8800), (0.1, 8600), (0.14, 8250), (0.16, 8100), (0.21, 7760), (0.25, 7590), (0.295, 7220), (0.33, 7020), (0.37, 6820), (0.41, 6670),
        (0.44, 6550), (0.5, 6280), (0.56, 6050), (0.65, 5778)]


def bv_teff(bv):
    """B-V -> Teff (K): the standard stars' (T_BV), redder than the Sun Ballesteros (2012)."""
    if bv is None:
        return None
    if bv <= T_BV[-1][0]:
        return _interp(T_BV, bv)
    bv = min(2.2, bv)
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
    """HYG record -> catalogue row (src 1) or None when it has no usable distance (plx: one for a star HYG has none of: a good one)."""
    d, far = _f(r.get("dist")), None
    if (not d or d <= 0 or d >= 100000) and plx and plx > 0:
        d, far = 1000.0 / plx, BRIGHT_PC
        r = dict(r, absmag="" if _f(r.get("mag")) is None else repr(_f(r["mag"]) - 5 * math.log10(d / 10)))
    mag, absmag, ci = _f(r.get("mag")), _f(r.get("absmag")), _f(r.get("ci"))
    if not d or d <= 0 or d >= 100000 or d > (far or max_pc(mag)):
        return None
    teff = bv_teff(ci)
    L = R = None
    if teff and absmag is not None:
        L = 10 ** (0.4 * (4.74 - (absmag + bc_v(teff))))
        R = math.sqrt(L) * (5772.0 / teff) ** 2
    bprp = None if ci is None else 1.3 * ci - 0.06   # rough B-V -> BP-RP, only used as a colour fallback
    ra, dec = hyg_pos(r)
    return [0, _r(ra, 6), _r(dec, 6), _r(1000.0 / d, 4), _r(mag, 3), _r(bprp, 3),
            _r(teff, 0), _r(R, 3), None, _r(L, 4), (r.get("spect") or None), 1, _r(mag, 3), 2 if teff else 0, 0.0]


class Hyg:
    """One HYG star. row = None: no usable distance. cited: its distance is a paper's, over every parallax."""
    __slots__ = ("disp", "al", "sp", "hip", "v", "bprp", "ra", "dec", "plx", "err", "row", "cited", "teff", "own")

    def __init__(self, r, hip2, new=None):
        self.disp, self.al = hyg_names(r)
        self.sp = r.get("spect") or None
        self.hip = int(r["hip"]) if r.get("hip") else None
        plx, err = hip2.get(self.hip, (None, None))
        colour = None
        if new:                                    # DR4's place, colour (saturated on the brightest) and, if better, parallax
            self.own = _f(new["v"])
            if new["ra"]:
                r = dict(r, ra=repr(_f(new["ra"]) / 15.0), dec=new["dec"], pmra="", pmdec="")
                if _f(new["plx"]) and _f(new["plx"]) > MIN_SN * _f(new["e_plx"]) and (err is None or _f(new["e_plx"]) < err):
                    plx, err, r["dist"] = _f(new["plx"]), _f(new["e_plx"]), ""
                if (_f(r.get("mag")) or 0.0) >= SATURATED_V:
                    colour = _f(new["bp_rp"])
        else:
            self.own = None
        self.v, ci = _f(r.get("mag")), _f(r.get("ci"))
        self.bprp = colour if colour is not None else None if ci is None else 1.3 * ci - 0.06
        self.ra, self.dec = hyg_pos(r)
        keys = ["HIP %s" % r.get("hip"), "HD %s" % r.get("hd"), r.get("gl")]
        pick = lambda t: next((t[k] for k in keys if k in t), None)
        self.teff, self.cited = pick(TEFF_K), pick(DIST_PC_OVER)
        pc = self.cited or pick(DIST_PC)
        if self.cited:
            r = dict(r, dist="")
        if pc:
            plx, err = 1000.0 / pc, 0.0
        self.row = hyg_row(r, plx if plx and plx > MIN_SN * err else None)
        if self.row and colour is not None:        # (its temperature: settle_teff, from this colour)
            self.row[5:10], self.row[13] = [_r(colour, 3), None, None, None, None], 0
        self.plx, self.err = (plx, err or None) if plx else (self.row[3] if self.row else None, None)


def load_hip2(path=HIP2):
    """hip -> (parallax, error) mas."""
    with gzip.open(path, "rt") as f:
        return {int(r["hip"]): (float(r["plx"]), float(r["e_plx"])) for r in csv.DictReader(f)}


def load_dr4(path=DR4):
    """DR3 source id -> (parallax, error) mas of Gaia DR4, zero point taken off."""
    with gzip.open(path, "rb") as f:
        b = f.read()
    n = struct.unpack_from("<I", b)[0]
    d = [b[4 + n * k:4 + n * (k + 1)] for k in range(12)]
    out, sid = {}, 0
    err = [0.005 * 1.035 ** k for k in range(256)]
    for d0, d1, d2, d3, d4, d5, d6, d7, p0, p1, p2, e in zip(*d):
        sid += d0 | d1 << 8 | d2 << 16 | d3 << 24 | d4 << 32 | d5 << 40 | d6 << 48 | d7 << 56
        out[sid] = (0.001 * math.exp((p0 | p1 << 8 | p2 << 16) / 1e6), err[e])
    return out


def load_own(path=DR4_HYG):
    """HYG id -> its line of dr4_hyg.csv.gz."""
    with gzip.open(path, "rt") as f:
        return {r["hyg"]: r for r in csv.DictReader(f)}


def load_hyg(text, hip2=None, own=None):
    """-> every HYG star but the Sun."""
    return [Hyg(r, hip2 or {}, (own or {}).get(r.get("id"))) for r in csv.DictReader(io.StringIO(text)) if r.get("id") != "0"]


# ---------------------------------------------------------------- Gaia
MIN_SN = 3.0                          # a bright star's parallax over its error: below, it gives no distance


def parse_gaia(records, dr4=None):
    """Gaia records (dicts, or CSV text) -> {source id: (row, hip or None, parallax error or None, hint)}. A row whose
    parallax is None had no usable one; hint = its other temperatures (gaia_hint). dr4: load_dr4()'s. Pure; unit-tested."""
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
        lum, new = _f(r["lum_flame"]), (dr4 or {}).get(int(r["source_id"]))
        if new:                                    # (the radius and the luminosity were made with DR3's)
            far = plx / new[0] if plx else None
            rad, lum = rad and far and rad * far, lum and far and lum * far * far
            plx, err = new
        v = None if c is None else g + v_minus_g(c)
        out[int(r["source_id"])] = ([int(r["source_id"]), _r(ra, 6), _r(dec, 6), _r(plx, 4), _r(g, 3), _r(c, 3),
                                     _r(_f(r["teff_gspphot"]), 0), _r(rad, 3), _r(_f(r["logg_gspphot"]), 2),
                                     _r(lum, 4), None, 0, _r(v, 3), 1 if _f(r["teff_gspphot"]) else 0, 0.0],
                                    int(hip) if hip else None, err, gaia_hint(r))
    return out


def gaia_hint(r):
    """(ESP-HS / ESP-ELS class "O" .. "M", "CSTAR" or "", ESP-HS Teff, a good GSP-Spec Teff, is BP-RP the star's own). Pure.
    ESP-HS at its grid's edge (~54,600 K) is a failed fit of a Sun-like star: nothing of it counts.
    BP + RP far over G (the corrected excess factor, Riello et al. 2021, Table 2): a bright neighbour's light in them.
    GSP-Spec's flags: digits 1-8 (broadening, velocity, flux noise, extrapolation) at most 1 and the KM-giant digit 13 = 0:
    with it set the Teff is the grid's 4,250 K whatever the star."""
    fl = r.get("flags_gspspec") or ""
    ok = len(fl) >= 13 and max(fl[:8]) <= "1" and fl[12] == "0"
    cls, hs = (r.get("spectraltype_esphs") or "").strip(), _f(r.get("teff_esphs"))
    if hs and hs > 50000:
        cls, hs = "", None
    c, ex = _f(r.get("bp_rp")), _f(r.get("phot_bp_rp_excess_factor"))
    own = True
    if c is not None and ex is not None:
        own = ex - (1.15436 + 0.033772 * c + 0.032277 * c * c if c < 0.5 else 1.057572 + 0.140537 * c if c >= 4 else
                    1.162004 + 0.011464 * c + 0.049255 * c * c - 0.005879 * c ** 3) < 0.5
    return cls, hs, _f(r.get("teff_gspspec")) if ok else None, own


NO_HINT = ("", None, None, True)


# ---------------------------------------------------------------- temperatures
# Teff by spectral type (K; subtype counted from O0 = 0, B0 = 10 ... M0 = 60): dwarfs Pecaut & Mamajek 2013 (v2022.04.16);
# giants to A as the dwarfs, then Cox 2000 to G5, K-M van Belle et al. 2021 (Table 9, binned); supergiants B Crowther et al.
# 2006 and Markova & Puls 2008, A-G Cox 2000, K-M Levesque et al. 2005 (Table 5)
T_V = [(3, 44900), (5, 41400), (7, 37100), (9, 33300), (10, 31400), (11, 26000), (12, 20600), (13, 17000), (15, 15700), (17, 14000),
       (18, 12300), (19, 10700), (20, 9700), (22, 8800), (25, 8100), (27, 7760), (30, 7220), (32, 6820), (35, 6550), (38, 6180),
       (40, 5930), (42, 5770), (45, 5660), (48, 5480), (50, 5270), (52, 5100), (53, 4830), (54, 4600), (55, 4440), (57, 4100),
       (60, 3850), (61, 3660), (62, 3560), (63, 3430), (64, 3210), (65, 3060), (66, 2810), (67, 2680), (68, 2570), (69, 2380)]
T_III = [(3, 43000), (5, 39500), (7, 35500), (9, 31800), (10, 29000), (11, 24500), (12, 20200), (13, 17000), (15, 15000), (17, 13200),
         (18, 12000), (19, 10800), (20, 9800), (22, 8900), (25, 8100), (27, 7700), (30, 7150), (35, 6470), (40, 5650), (45, 5060),
         (48, 4800), (50, 4720), (51, 4580), (52, 4400), (53, 4200), (54, 4030), (55, 3920), (60, 3840), (61, 3740), (62, 3640),
         (63, 3555), (64, 3475), (65, 3360), (66, 3240), (67, 3120), (68, 3000), (69, 2900)]
T_I = [(3, 42000), (5, 38500), (7, 34500), (9, 31000), (10, 27500), (11, 21500), (12, 18500), (13, 15800), (15, 13700), (18, 12000),
       (20, 9800), (22, 9000), (25, 8500), (30, 7500), (32, 7100), (35, 6500), (38, 6000), (40, 5450), (42, 5200), (45, 4930),
       (48, 4650), (50, 4450), (51, 4150), (52, 4050), (53, 3990), (55, 3850), (60, 3790), (61, 3745), (62, 3660), (63, 3605),
       (64, 3535), (65, 3450), (66, 3350), (69, 3100)]
# the main sequence: V absolute magnitude -> Teff (the same table as T_V)
T_MV = [(-5.8, 44900), (-4.8, 37100), (-3.9, 31400), (-3.0, 26000), (-1.8, 20600), (-1.2, 17000), (-0.4, 14000), (0.5, 10700),
        (0.99, 9700), (1.35, 8800), (2.01, 8100), (2.57, 7220), (3.37, 6550), (4.05, 6180), (4.8, 5770), (5.3, 5480), (5.78, 5270),
        (6.5, 4830), (7.28, 4440), (8.16, 4100), (8.8, 3850), (9.64, 3660), (10.21, 3560), (11.15, 3430), (12.61, 3210),
        (14.15, 3060), (16.32, 2810), (17.7, 2680), (19.2, 2420), (19.75, 2350)]
# red giants: BP-RP -> Teff: the median colours of this catalogue's own K5-M7 III types at their T_III, joined to teff_bprp at 1.6;
# the dwarfs' relation runs 200-700 K cold there (a Mira came out at 2,300 K and 1,700 R_sun)
T_RED_GIANT = [(1.6, 4139), (1.86, 3880), (1.99, 3790), (2.13, 3710), (2.3, 3630), (2.56, 3555), (2.82, 3475), (3.2, 3360),
               (3.52, 3240), (4.29, 3120), (5.0, 3020), (6.5, 2900)]
CLASS_T = {"O": (28000, 60000), "B": (9300, 32500), "A": (6900, 11000), "F": (5600, 8000), "G": (4700, 6600), "K": (3600, 5700),
           "M": (2200, 4200), "CSTAR": (2200, 4600)}     # what a Gaia class allows


def _interp(tab, x, log=True):
    if x <= tab[0][0]:
        return float(tab[0][1])
    for (a, ta), (b, tb) in zip(tab, tab[1:]):
        if x <= b:
            f = (x - a) / (b - a)
            return math.exp(math.log(ta) + f * (math.log(tb) - math.log(ta))) if log else ta + f * (tb - ta)
    return float(tab[-1][1])


def abs_v(row):
    return None if row[12] is None or not row[3] or row[3] <= 0 else row[12] - 5 * math.log10(100.0 / row[3])


def ms_mv(t):
    """The main sequence's V absolute magnitude at Teff t. Pure."""
    return _interp([(math.log(b), a) for a, b in reversed(T_MV)], math.log(t), log=False)


def giant_colour(bprp, mv):
    return bprp is not None and mv is not None and bprp > 1.6 and mv < 5.0


# white dwarfs: BP-RP -> Teff, medians of the 16,000 within 100 pc (hydrogen atmospheres; over 26,000 K 700 brighter ones behind
# little dust) of Gentile Fusillo et al. 2021; helium ones differ by < 3 % under 20,000 K. The main sequence's relation is up to 23 %
# too cool for them (40 Eri B: 13,900 K, by its spectrum 17,200)
T_WHITE = [(-0.53, 62000), (-0.494, 42000), (-0.465, 34300), (-0.436, 30400), (-0.41, 28200), (-0.373, 26400), (-0.34, 24300), (-0.295, 21700),
           (-0.26, 19750), (-0.216, 17800), (-0.177, 16200), (-0.124, 14700), (-0.075, 13500), (-0.022, 12400), (0.025, 11600), (0.076, 10900),
           (0.125, 10350), (0.174, 9800), (0.226, 9280), (0.274, 8840), (0.324, 8400), (0.377, 7980), (0.428, 7620), (0.476, 7310), (0.552, 6890),
           (0.648, 6450), (0.749, 6070), (0.851, 5720), (0.949, 5440), (1.052, 5170), (1.145, 4930), (1.245, 4710), (1.34, 4490), (1.439, 4270),
           (1.529, 4070), (1.63, 3930), (2.0, 3300)]


def white_colour(bprp, mv):
    """So faint for its colour that it is a white dwarf (all of Gentile Fusillo et al.'s within 100 pc are). Pure."""
    return bprp is not None and mv is not None and mv > 8.0 + 3.5 * bprp


def teff_colour(bprp, mv=None):
    """BP-RP -> Teff: the white dwarfs' and the red giants' own relations, else teff_bprp (that of the client too). Pure."""
    if white_colour(bprp, mv):
        return _interp(T_WHITE, bprp)
    return _interp(T_RED_GIANT, bprp) if giant_colour(bprp, mv) else teff_bprp(bprp)


TYPE_RE = re.compile(r"^(sd|[dg])?\s*([OBAFGKM])\s*(\d(?:\.\d+)?)?")


def type_teff(sp, mv=None):
    """Spectral type -> (Teff, has a subtype (a peculiar A star's says little), luminosity class "V" / "III" / "I", class given)
    or None. Without a class: by the absolute magnitude. Pure."""
    m = TYPE_RE.match(sp or "")
    if not m or m[1] == "sd":
        if sp and re.match(r"^m($|[^a-z])", sp):         # Gliese's "m": a red dwarf of no further type
            return (min(_interp(T_MV, mv), 3850.0) if mv is not None else 3300.0), False, "V", True
        m = re.match(r"^(k|g|f|a)(?:$|[^a-z])", sp or "")
        return (_interp(T_V, "OBAFGKM".index(m[1].upper()) * 10 + 5), False, "V", True) if m else None
    k = "OBAFGKM".index(m[2]) * 10 + float(m[3] or 5)
    rest = sp[m.end():]
    c = re.search(r"(IV|V|I{1,3})", rest)
    lum = "V" if m[1] == "d" else "III" if m[1] == "g" else None if not c else {"V": "V", "IV": "III" if k >= 45 else "V", "I": "I"}.get(c[1], "III")
    given = lum is not None
    if not given:
        lum = "V"
        if mv is not None and mv < _interp([(b, ms_mv(t)) for b, t in T_V], k, log=False) - (1.5 if k >= 40 else 2.5):
            lum = "I" if mv < -4 else "III"
    return _interp({"V": T_V, "III": T_III, "I": T_I}[lum], k), m[3] is not None and not (18 <= k < 30 and "p" in rest), lum, given


HOT_TYPE = 17000.0


def bv_type_teff(row, tt):
    """A hot star with a type whose colour is a measured B-V (the brightest: Gaia's saturate): two parts the type's Teff, one part that
    of the B-V behind the map's dust; from HOT_TYPE on the type's alone. Against the published Teffs of 977 such stars (PASTEL, Zorec et al. 2009)
    rms 9 %, the type alone 9 %, the colour alone 20 %. Pure."""
    if tt[0] >= HOT_TYPE:
        return tt[0]
    dust = dust_at(row[1], row[2], row[3]) if row[3] < 1000.0 / DUST_FREE_PC else 0.0
    return math.exp((2.0 * math.log(tt[0]) + math.log(bv_teff((row[5] + 0.06) / 1.3 - dust / 3.1))) / 3.0)


def white_dwarf_teff(sp):
    """"DA5" -> 50,400 / 5 K (the type's own definition); a D without a number: 8,000 K. Pure."""
    m = re.match(r"^D[ABCOQZX]*\s*(\d(?:\.\d+)?)?", sp or "")
    return None if not m else 50400.0 / max(float(m[1]), 0.5) if m[1] else 8000.0


# A_V per E(BP-RP) of a little dust by Teff: GSP-Phot's own A0 / E(BP-RP) (medians of 170,000 stars of this catalogue): BP and RP
# are broad, so the same dust reddens a hot star more. More dust reddens less and less (AV_BEND)
AV_PER_E = [(3300, 2.39), (3700, 2.53), (4100, 2.57), (4550, 2.47), (5150, 2.38), (6000, 2.19), (7200, 2.08), (8900, 1.97),
            (12000, 1.93), (17000, 1.87), (25000, 1.82), (40000, 1.79)]
AV_BEND = (0.02, 0.033)               # per mag of A_V, below / above 5500 K
DUST_FREE_PC = 50.0                   # the Local Bubble: 14,000 stars nearer than this show no excess (-0.01 +- 0.02 mag)


def av_of(e, t):
    """E(BP-RP) -> A_V of a star of this Teff. zeta1 Sco (B1 Iae, E 1.1): 2.1, from its B-V 2.05; Cyg OB2 #5: 5.7. Pure."""
    if e <= 0:
        return 0.0
    r = _interp(AV_PER_E, t) * e
    return r / (1.0 - AV_BEND[t > 5500] * min(r, 12.0))


LUM_HOT = 1.5e6                       # L_sun: the most luminous O stars of the Galaxy
# by Teff the most luminous giants (the AGB's end, M_bol -7.1: Paczynski 1971; no supergiant is cooler than ~3,450 K: Levesque et
# al. 2005), red supergiants (log L 5.5: Davies, Crowther & Beasor 2018) and yellow hypergiants
# (at 3,450 K log L 5.45: no star over 1,500 R_sun is known)
LUM_COOL = [(3350, 5.6e4), (3450, 2.85e5), (3600, 3.2e5), (4000, 3.2e5), (5000, 5e5)]


def light_of(mv, t):
    """Absolute V without dust -> L_sun. Pure."""
    return 10 ** (0.4 * (4.74 - (mv + bc_v(min(max(t, 2900.0), 50000.0)))))       # (the correction's own range)


@functools.lru_cache(maxsize=1)
def dust_map():
    with gzip.open(DUST) as f:
        return struct.unpack("<64800H", f.read())


def _galactic(ra, dec):
    x, y, z = _vec(ra, dec)
    return (-0.0548755604 * x - 0.8734370902 * y - 0.4838350155 * z, 0.4941094279 * x - 0.4448296300 * y + 0.7469822445 * z,
            -0.8676661490 * x - 0.1980763734 * y + 0.4559837762 * z)


def pix_nest(order, x, y, z):
    """The nested HEALPix pixel of a unit vector (Gorski et al. 2005). Pure."""
    ns = 1 << order
    tt = (math.atan2(y, x) % (2 * math.pi)) / (0.5 * math.pi)
    if abs(z) <= 2.0 / 3.0:
        t1, t2 = ns * (0.5 + tt), ns * z * 0.75
        jp, jm = math.floor(t1 - t2), math.floor(t1 + t2)
        ifp, ifm = jp >> order, jm >> order
        face = (ifp | 4) if ifp == ifm else ifp if ifp < ifm else ifm + 8
        ix, iy = jm & (ns - 1), ns - (jp & (ns - 1)) - 1
    else:
        nt = min(3, int(tt))
        tp, tmp = tt - nt, ns * math.sqrt(3 * (1 - abs(z)))
        jp, jm = min(int(tp * tmp), ns - 1), min(int((1 - tp) * tmp), ns - 1)
        face, ix, iy = (nt, ns - jm - 1, ns - jp - 1) if z > 0 else (nt + 8, jp, jm)
    out = 0
    for b in range(order):
        out |= ((ix >> b) & 1) << (2 * b) | ((iy >> b) & 1) << (2 * b + 1)
    return (face << (2 * order)) + out


@functools.lru_cache(maxsize=1)
def dust_map3():
    """(order, ln distances, low bytes, high bytes) of dust_map.bin.gz"""
    with gzip.open(DUST3D) as f:
        raw = f.read()
    order, n = raw[0], raw[1]
    pc = struct.unpack_from("<%df" % n, raw, 2)
    size, at = n * 12 * 4 ** order, 2 + 4 * n
    return order, [math.log(v) for v in pc], raw[at:at + size], raw[at + size:at + 2 * size]


@functools.lru_cache(maxsize=1 << 16)
def _dust_line(pix):
    order, le, lo, hi = dust_map3()
    out, a = [], 0
    for k in range(pix, len(lo), 12 * 4 ** order):
        a += lo[k] + 256 * hi[k]
        out.append(a / 200.0)
    return out


def dust_at(ra, dec, plx):
    """A_V of the dust between the Sun and this place, by the 3D map."""
    order, le, _, _ = dust_map3()
    line = _dust_line(pix_nest(order, *_galactic(ra, dec)))
    x = (math.log(1000.0 / plx) - le[0]) / (le[1] - le[0])
    if x <= 0:
        return line[0] * 1000.0 / plx / math.exp(le[0])
    j = min(int(x), len(le) - 2)
    return line[j] + (line[j + 1] - line[j]) * min(x - j, 1.0)


def most_av(ra, dec):
    """The most A_V a star in this direction can have: all the dust of its sight line (the largest of the 1 deg cell, the map's
    errors on top)."""
    x, y, z = _galactic(ra, dec)
    l, b = math.degrees(math.atan2(y, x)) % 360.0, math.degrees(math.asin(max(-1.0, min(1.0, z))))
    return 1.2 * dust_map()[min(int(90.0 - b), 179) * 360 + int(l) % 360] / 100.0 + 0.1


CARBON = re.compile(r"^[CNRS]([\s\d:.,/(e+-]|v|$)")


def less_dust(row, t, src, slack=0.0):
    """(Teff, tsrc) once more: a Teff whose colour needs more dust than its sight line holds is too warm (32 Com, M0 III at the
    galactic pole: GSP-Phot 4,490 K behind A_V 1.4, where the sky has 0.1): the colour's behind the dust there is. slack = the
    A_V let pass on top (a hot star may have its own dust or disc). Not inside the Local Bubble. A carbon or S star's bands
    redden it, no dust: its colour's Teff, as the others of its kind (A_V of 4 at b 33). Unit-tested."""
    c = row[5]
    if not t or c is None or src not in (1, 3, 5) or not row[3] or row[3] >= 1000.0 / DUST_FREE_PC:
        return t, src
    mv = abs_v(row)
    lum = "III" if mv is not None and mv < 5.0 else "V"
    if c > 1.4 and CARBON.match(row[10] or ""):
        return teff_colour(c, mv), 2
    most = most_av(row[1], row[2])
    if av_of(c - colour_of(t, lum), t) <= most + slack:
        return t, src
    t2 = t
    for _ in range(3):
        t2 = teff_colour(c - most / _interp(AV_PER_E, t2), mv)
    return (t2, 8) if t2 < t else (t, src)


def excess_of(a, t):
    """av_of back: A_V -> E(BP-RP) of a star of this Teff. Pure."""
    if a <= 0:
        return 0.0
    k = AV_BEND[t > 5500]
    r = a / (1.0 + k * a)
    return (r if r <= 12.0 else a * (1.0 - 12.0 * k)) / _interp(AV_PER_E, t)


def error_t(t):
    """GSP-Phot's error in ln Teff, against the spectra of 550,000 stars and the types of 31,000 hot ones"""
    return 0.035 if t < 8000 else 0.06 if t < 15000 else 0.10


def solve_dust(c, a0, t0, mv):
    """The likeliest (Teff, A_V, chi2) of a star of the colour c whose Teff is t0 (its error: error_t) behind the map's dust a0
    (0.06 mag and 13 %). The site's tools/stars/solve.py has the same law for two billion stars. Pure."""
    lum = "III" if mv is not None and mv < 5.0 else "V"
    col = lambda lt: colour_of(5.0 * round(math.exp(lt) / 5.0), lum)            # (cached)
    st, sa = error_t(t0), math.hypot(0.06, 0.13 * a0)
    l0 = lt = math.log(t0)
    a, x2 = a0, 0.0
    for k in range(3):
        t = math.exp(lt)
        b = max((col(lt - 0.02) - col(lt + 0.02)) / 0.04, 0.05)
        e = (excess_of(a + 0.05, t) - excess_of(max(a - 0.05, 0.0), t)) / (0.05 + min(a, 0.05))
        r = c - col(lt) - excess_of(a, t) - b * (lt - l0) + e * (a - a0)
        s = (b * st) ** 2 + (e * sa) ** 2 + 0.0008
        if k == 0:
            x2 = r * r / s
        lt, a = l0 - b * st * st * r / s, max(a0 + e * sa * sa * r / s, 0.0)
    return math.exp(lt), a, x2


def bright_enough(c, mv, t, slack=0.7):
    """Has a star of this colour and absolute V, behind the dust that Teff t asks for, the light of a main-sequence star of t (0.7 mag:
    the zero-age one)? Pure."""
    return mv - av_of(c - colour_of(t), t) <= ms_mv(t) + slack


def with_dust(row, t, src):
    """(Teff, tsrc) once more, with the 3D map's dust: a colour's own Teff (2, 8) becomes the colour's behind that dust (8), GSP-Phot's
    (1) and the dust, each with its error, become the pair that gives the colour seen. More than 4 sigma apart: a cool star's Teff
    is the wrong one (against spectra 15 % too warm there), a hot star may have a cloud of its own: it keeps its Teff. The map's
    error is much for a hot star's colour: it is no hotter than the main sequence's faint edge at its brightness. Not for white
    dwarfs, carbon stars and inside the Local Bubble. Unit-tested."""
    c, mv = row[5], abs_v(row)
    if not t or c is None or mv is None or src not in (1, 2, 8) or row[3] >= 1000.0 / DUST_FREE_PC or mv > 8.0 + 3.5 * c or (
            c > 1.4 and CARBON.match(row[10] or "")):
        return t, src
    a = dust_at(row[1], row[2], row[3])
    if src == 1:
        t2, _, x2 = solve_dust(c, a, t, mv)
        if x2 <= 16.0:
            return t2, 1
        if t > 8000 or excess_of(a, t) > c - colour_of(t, "III" if mv < 5.0 else "V"):
            return t, 1
    if src == 2 and abs(t - teff_colour(c, mv)) > 1.0:                      # (dusty_ms_teff's, a class's limit)
        return t, src
    t2 = t
    for _ in range(4):
        t2 = teff_colour(c - excess_of(a, t2), mv)
    if t2 > 9300 and not bright_enough(c, mv, t2):
        lo, hi = teff_colour(c, mv), t2
        for _ in range(20):
            m = math.sqrt(lo * hi)
            lo, hi = (m, hi) if bright_enough(c, mv, m) else (lo, m)
        t2 = lo
    return t2, 8


def max_excess(t, plx):
    """The most E(BP-RP) dust gives a star of this Teff and parallax: the O and B stars sit in their clouds. Pure."""
    kpc = 1.0 / max(plx or 1.0, 0.1)
    return min(0.25 + 6 * kpc, 1.3 + 1.2 * kpc) if t > 9500 else 0.25 + 1.2 * kpc


def type_fits(row, tt, mv):
    """Can the star be of this type? (HYG has the companion's for Dubhe, Izar, Mebsuta.) Dust only reddens, and only so much:
    the O and B stars sit in their clouds, the others in the thin dust near the Sun; a dwarf is no supergiant, and nothing
    but a subdwarf (HD's "B5" for the sdB star HD 149382) is far fainter than the main sequence behind that dust. Pure."""
    t, sub, lum, given = tt
    red = None
    if row[5] is not None:
        red = row[5] - colour_of(t, lum)
        # a colour made from B-V (the brightest and Hipparcos' own) stays at 1.4-1.7 from M0 to M8: TiO's bands darken B and V
        # alike (Rasalgethi, M5 II, 1.45: 4,380 K by it)
        if t < 3800 and 1.4 < row[5] < 2.0 and lum != "V" and (not row[0] or row[12] < SATURATED_V):
            red = max(red, 0.0)
        if red < -0.3 or red > max_excess(t, row[3]):
            return False
    own = None if mv is None else mv - av_of(red or 0.0, t)
    if own is not None and own > ms_mv(t) + (6.0 if red is None else 3.0 if t > 9500 else 2.5):
        return False
    if own is not None and t > 9500 and light_of(own, t) > 5 * LUM_HOT:     # a red star with its hot companion's type
        return False
    return not (given and lum == "V" and mv is not None and mv < ms_mv(t) - (5.0 if t > 9500 else 3.0))


@functools.lru_cache(maxsize=None)
def colour_of(t, lum="V"):
    """Teff -> BP-RP without dust (teff_colour back). Pure."""
    lo, hi = -0.6, 5.0
    for _ in range(40):
        c = 0.5 * (lo + hi)
        if teff_colour(c, 0.0 if lum != "V" else None) > t:
            lo = c
        else:
            hi = c
    return 0.5 * (lo + hi)


def colour_misleads(row, tt):
    """Is the star's colour no thermometer, so that its type's Teff holds? From ~B5 on the colours hardly change (Bellatrix:
    14,200 K by its colour, 20,200 K by its type; with the first its radius is 1.4 x the measured one: JMDC, Duvert 2016);
    behind dust a hot star or a supergiant looks cooler than it is (epsilon Aur, F0 Ia: 6,200 K). Pure."""
    t, _, lum, given = tt
    if t >= 14500:
        return True
    dusty = (t > 9500 or (given and lum == "I")) and row[3] and row[3] < 1000.0 / DUST_FREE_PC and row[5] is not None
    return bool(dusty) and row[5] - colour_of(t, lum) > 0.1


def dust_av(row):
    """The dust between the Sun and a star (A_V, mag): its colour less its Teff's (E(BP-RP)). A settled row; 0 where the Teff is
    the colour's own (dust unknown; not where it was found with the dust: dusty_ms_teff) and inside the Local Bubble. A Teff that is too warm finds too much dust, and the two
    errors leave the radius alone: it follows the colour and V together. No more of it than its sight line holds, nor than leaves
    a cool star the most luminous one (LUM_COOL). Unit-tested."""
    if row[6] is None or row[5] is None or row[13] in (0, 7) or not row[3] or row[3] >= 1000.0 / DUST_FREE_PC:
        return 0.0
    mv = abs_v(row)
    e = row[5] - colour_of(row[6], "III" if mv is not None and mv < 5.0 else "V")
    if row[13] == 2 and (row[6] < 9300 or e < 0.1):
        return 0.0
    if e <= 0:
        return 0.0
    av = min(av_of(min(e, max_excess(row[6], row[3])), row[6]), most_av(row[1], row[2]))
    if row[6] < 8000 and mv is not None:
        av = min(av, max(2.5 * math.log10(_interp(LUM_COOL, row[6]) / light_of(mv, row[6])), 0.0))
    return round(av, 2)


def dusty_ms_teff(bprp, mv):
    """A hot star's Teff from its colour and brightness: the main-sequence star that, behind dust, looks like this one; one
    brighter than any of them has left the sequence: the hottest its light allows (LUM_HOT); None: no hot star is that
    bright. Pure."""
    def search(cooler):
        lo, hi = 9300.0, 45000.0
        for _ in range(40):
            t = math.sqrt(lo * hi)
            lo, hi = (lo, t) if cooler(t, mv - av_of(bprp - colour_of(t), t)) else (t, hi)
        return math.sqrt(lo * hi)
    t = min(search(lambda t, m: m >= ms_mv(t)), search(lambda t, m: light_of(m, t) > LUM_HOT))
    return t if t > 9301 else None


def settle_teff(row, hint=NO_HINT, cited=None):
    """(Teff or None, tsrc) of a catalogue row: what it has, unless something better contradicts it. Pure; unit-tested."""
    if cited:
        return float(cited), 6
    mv, sp, (cls, hs, spec, own) = abs_v(row), row[10], hint
    if not own and mv is not None and mv > ms_mv(teff_colour(row[5], mv)) + 1.5:
        row = row[:5] + [None] + row[6:]             # too faint for its colour, and that is a neighbour's light: no colour
    if white_colour(row[5], mv) and (not sp or sp.startswith("D")):          # (no library of GSP-Phot's or ESP-HS's has white dwarfs)
        return teff_colour(row[5], mv), 2
    t, src = (row[6], row[13]) if row[6] else (None, 0)
    if t is None:
        t = teff_colour(row[5], mv)
        src = 2 if t else 0
        if not t and not own and (hs or spec):
            t, src = (hs, 4) if hs else (spec, 5)
    tt = said = type_teff(sp, mv)
    if tt and not type_fits(row, tt, mv):
        tt = None
    if t is None:                                                        # no colour, no GSP-Phot
        if tt:
            return tt[0], 3
        wd = white_dwarf_teff(sp)
        if wd:
            return wd, 3
        return (_interp(T_MV, mv), 7) if mv is not None else (None, 0)
    off = lambda ref: abs(math.log(t / ref))
    if tt and tt[1]:                                                     # a type with its subtype
        if src == 2 and tt[0] > 9300 and mv is not None and (not row[0] or row[12] < SATURATED_V):
            return bv_type_teff(row, tt), 3
        if off(tt[0]) <= (0.17 if tt[0] < 7000 else 0.25 if tt[0] < 10000 else 0.38):
            return (tt[0], 3) if src == 2 and colour_misleads(row, tt) else (t, src)
        if hs and abs(math.log(hs / tt[0])) < 0.25:
            return hs, 4
        return tt[0], 3
    if white_dwarf_teff(sp) or (sp or "").startswith("sd"):
        return t, src
    # over 13,000 K ESP-HS is the better one (against types: -0.05 in ln Teff, GSP-Phot -0.10 at 14,000 K, -0.24 at 28,000 K)
    if hs and cls in ("O", "B", "A") and (
            off(hs) > 0.38 or src == 1 and hs > 13000 and cls != "A" and (mv is None or row[5] is None or bright_enough(row[5], mv, hs))):
        return hs, 4
    if spec and off(spec) > 0.2 and spec < 8000 and cls not in ("O", "B"):
        return spec, 5
    if cls in CLASS_T and not hs and row[5] is not None:
        lo, hi = CLASS_T[cls]
        if t > hi * 1.1 or t < lo / 1.1:
            if cls in ("O", "B"):
                # its type says so too (B8p; B2 deep in a cloud); not a pair's ("B + M1e": the light is the red one's)
                if said and "+" not in sp and lo / 1.1 <= said[0] <= hi * 1.1:
                    return min(max(said[0], lo), hi), 3
                if re.match("[dg]?[AFGKM]", sp or ""):                   # a cooler type (Am), a giant with a hot companion
                    return t, src
                hot = dusty_ms_teff(row[5], mv) if mv is not None and mv < 2.5 else None
                return (min(hot, hi), 2) if hot else (t, src)
            c = teff_colour(row[5], mv)
            if c and lo / 1.1 <= c <= hi * 1.1:
                return c, 2
            if cls in ("M", "CSTAR") and c:
                return min(max(c, lo), hi), 2
    return t, src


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
    gaia = [(row, hip, error, hint)]. A pair of catalogue entries is one star when Gaia's own cross-match says so or the places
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


def warm(row, hint, cited):
    """Write the settled Teff and the dust into the row; what was derived from the old Teff goes."""
    t, src = settle_teff(row, hint, cited)
    said = type_teff(row[10], abs_v(row))
    if said and said[3] and said[2] == "I" or hint[1]:                   # a supergiant's type, a Teff from its hot lines
        slack = 99.0
    elif t and t > 8000 and (src != 1 or said and said[0] > 8000):       # a hot type (the HD's "A0" of an F star; mu CMa has
        slack = 0.3 if t < 10500 else 1.0                                # its companion's); a Be star's disc reddens it too
    else:
        slack = 0.0
    t1, src1 = less_dust(row, t, src, slack)
    t, src = with_dust(row, t1, src1)
    # the dust must not take a star away from its type (HD 114529, B8 V: 19,800 K; mu Cep, M2 Ia, 4,030 K): then the type's Teff
    if src == 8 and src1 != 8 and said and said[1] and type_fits(row, said, abs_v(row)):
        off = abs(math.log(t / said[0]))
        # (a cool giant's colour is the better thermometer, 1.2 % against spectra, its type 5 %: only what is far off. A supergiant's
        # colour is not a giant's, a hot star's hardly changes)
        slip = 0.03 if said[2] == "I" and said[0] < 4500 else 0.07 if said[2] == "I" and said[0] < 7000 else 0.12 if said[0] < 5500 else 0.10 if said[0] < 7000 else 0.15 if said[0] < 10000 else 0.25
        if off > abs(math.log(t1 / said[0])) and off > slip:
            t, src = said[0], 3
    if src == 2 and row[6] is None and t == teff_colour(row[5], abs_v(row)) and row[5] >= T_HOT[-1][0] and not (
            giant_colour(row[5], abs_v(row)) or white_colour(row[5], abs_v(row))):
        row[13] = 2                                # (the client has this relation too)
        return
    if t != row[6]:
        row[6], row[7], row[8], row[9] = _r(t, 0), None, None, None
    row[13] = src
    row[14] = dust_av(row)


def merge(gaia, hyg):
    """Gaia {id: (row, hip, error, hint)} + HYG stars -> list of (display, aliases, row), brightest (V) first."""
    gaia = list(gaia.values())
    hyg = hyg_unique(hyg)
    pairs, close = match(gaia, hyg)
    owner = {j: i for i, j in pairs.items()}
    ghosts = set()
    second = {}                                    # the brightest unnamed companion: its star's name + " B"
    for i, j in pairs.items():                     # its V, its distance
        row, _, err = gaia[j][:3]
        h = hyg[i]
        # its colour: Gaia's BP and RP saturate on the brightest (Mizar, A2 V, came out at 6,700 K): the measured B-V there
        if h.bprp is not None and (row[5] is None or h.v < SATURATED_V):
            row[5] = _r(h.bprp, 3)
            if h.row:
                row[6], row[13] = h.row[6], h.row[13]
        # is the light of its close neighbours in this star's V?
        mates = [k for k in close[i] if k != j and k not in owner]
        alone = row[12]
        lit = [gaia[k][0][12] for k in close[i] if k != j and gaia[k][0][12] is not None]
        if h.own is not None:                      # (yes, DR4 says: the light of the others taken off)
            row[12] = _r(h.own, 3)
        elif not (alone is not None and lit and abs(_sum_mag([alone] + lit) - h.v) < abs(alone - h.v)):
            row[12] = h.v
            # a neighbour this bright and this close would have been in Hipparcos' V: Gaia's double record of one star
            v0 = _vec(row[1], row[2])
            false = [k for k in mates if math.dist(v0, _vec(gaia[k][0][1], gaia[k][0][2])) < GHOST_AS * ARCSEC
                     and (gaia[k][0][12] or gaia[k][0][4]) < h.v + 1.0]
            ghosts.update(false)
            mates = [k for k in mates if k not in ghosts]
        use_hip = h.plx and (h.cited or row[3] is None or (h.err and err and h.err < err)) and (not h.err or h.plx > MIN_SN * h.err)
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
    for j, (row, hip, err, *hint) in enumerate(gaia):
        h = hyg[owner[j]] if j in owner else None
        if j in ghosts or row[3] is None or row[3] < 1000.0 / (BRIGHT_PC if h else max_pc(row[12])):
            continue
        if row[12] is None:                        # no colour: a Sun-like star's
            row[12] = _r(row[4] + v_minus_g(0.82), 3)
        name = "Gaia DR3 %d" % row[0]
        if h:
            row[10] = h.sp
        warm(row, hint[0] if hint else NO_HINT, h.teff if h else None)
        if h:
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
        if h.own is not None:
            h.row[4] = h.row[12] = _r(h.own, 3)
            h.row[7] = h.row[9] = None
        warm(h.row, NO_HINT, h.teff)
        stars.append((h.disp, h.al, h.row))
    # (equal V by Gaia id, then name: the archive's row order is arbitrary, and the rank is the star's index everywhere)
    stars.sort(key=lambda s: (s[2][12] if s[2][12] is not None else 99, s[2][0], s[0]))
    if len(stars) > TOP:
        near = [s for s in stars[TOP:] if s[2][3] > 1000.0 / NEAR_PC or GLIESE.match(s[0]) or any(map(GLIESE.match, s[1]))]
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


# BP-RP without dust -> Teff over 7,000 K: Pecaut & Mamajek's standards (table of 2022.04.16) and, from B9 up, the ESP-HS and type
# medians of 10,000 stars of this catalogue behind < 0.4 mag. (Up to v3.5.5 5 % too hot for A stars, 10-20 % for B7-B9: the
# colours are flat there. The engine's render/sky.cpp bp_rp and tools/startree/common.py have the same table.)
T_HOT = [(-0.6, 40000), (-0.5, 40000), (-0.4, 30000), (-0.34, 22500), (-0.275, 17500), (-0.225, 15300), (-0.175, 13300), (-0.13, 11600),
         (-0.09, 10600), (-0.04, 9750), (0.0, 9400), (0.11, 8620), (0.19, 8130), (0.32, 7540), (0.45, 7050)]


def teff_bprp(c):
    """Gaia BP-RP -> Teff K; under 7,000 K the old client's relation (srStarTeffBpRp). Pure."""
    if c is None or not math.isfinite(c):
        return None
    c = max(-0.6, min(5.0, c))
    if c < T_HOT[-1][0]:
        return _interp(T_HOT, c)
    if c > 2.0:
        return max(2300.0, 3550.0 - 420.0 * (c - 2.0))
    th = 0.4929 + 0.5092 * c - 0.0353 * c * c
    return 5040.0 / th


def sky_record(row):
    """One 16-byte record: f32 x,y,z (pc, ICRS), i16 absolute V*100 (32767 unknown), u16 Teff K. Pure."""
    ra, dec, plx, mag, bprp, teff = row[1], row[2], row[3], row[12], row[5], row[6]
    t = teff if teff else teff_bprp(bprp)
    t = int(round(max(1500.0, min(65000.0, t)))) if t else 0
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


def sky_dust(stars):
    """sky/av.bin. Pure."""
    return struct.pack("<%dH" % len(stars), *(min(65535, int(round(s[2][14] * 100))) for s in stars))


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
            "fields": "f32 x,y,z pc ICRS; i16 absmag*100 (32767 unknown); u16 teff K", "band": "V", "epoch": EPOCH,
            "av": "u16 A_V*100", "tsrc": {name: sum(1 for s in stars if s[2][13] == k) for k, name in enumerate(TSRC)},
            "dusty": sum(1 for s in stars if s[2][14] > 0)}
    return tiers, meta


# ---------------------------------------------------------------- the gate: no star is looked at by hand, whatever the count
BAD_SHARE = 1e-5                      # of the stars a check may find (a few odd real ones) before the feed is refused


def star_faults(row):
    """What no real star is, from a settled row: a list of check names. Pure; unit-tested. The engine's own laws are checked
    on every star by the site's tools/starsweep/audit.py; this one stands before the publishing."""
    t, mv = row[6] or teff_bprp(row[5]), abs_v(row)
    mv = None if mv is None else mv - row[14]                   # (without its dust)
    if not t:
        return ["teff_unknown"]
    if not (1500 <= t <= 200000):
        return ["teff_range"]
    if mv is None:
        return []
    if not (-11 <= mv <= 25):
        return ["absmag_range"]
    lum = light_of(mv, t)
    r = math.sqrt(lum) * (5772.0 / t) ** 2
    out = []
    if r > 1600:                                                # the largest known ~1,500 R_sun
        out.append("oversize")
    if t < 8000 and lum > 6e5:                                  # over the Humphreys-Davidson limit (LUM_COOL)
        out.append("too_bright")
    # neither an O dwarf nor a hot subdwarf. One whose own colour is that hot is real, whatever its size: the O subdwarf
    # HD 49798 has 1.05 R_sun (only a Teff from elsewhere, against the colour, can be a wrong one)
    if t > 30000 and 0.45 < r < 2 and (row[5] is None or row[5] - colour_of(t) > 0.1):
        out.append("hot_tiny")
    return out


def feed_check(stars):
    """-> {check: (count, first names)} over every star, and the checks over the limit. Pure."""
    found = {}
    for s in stars:
        for f in star_faults(s[2]):
            n, names = found.get(f, (0, []))
            found[f] = (n + 1, names + [s[0]] if n < 8 else names)
    limit = max(5, int(BAD_SHARE * len(stars)))
    return found, sorted(f for f, (n, _) in found.items() if n > limit or f.startswith("teff"))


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
    "g.phot_bp_rp_excess_factor, "
    "a.teff_gspphot, a.radius_gspphot, a.logg_gspphot, a.radius_flame, a.lum_flame, a.spectraltype_esphs, a.teff_esphs, "
    "a.teff_gspspec, a.flags_gspspec, h.original_ext_source_id AS hip "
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
    hyg = load_hyg(hy.decode("utf-8", "replace"), load_hip2(), load_own())
    gaia = parse_gaia(fetch_gaia(), load_dr4())
    stars = merge(gaia, hyg)
    print("gaia rows", len(gaia), "hyg", len(hyg), "merged", len(stars))
    print("V <=", {m: sum(1 for s in stars if s[2][12] is not None and s[2][12] <= m) for m in (3, 5, 6, 6.5, 7)})
    if len(stars) < MIN_ROWS:
        sys.exit("only %d stars, refusing to publish" % len(stars))
    found, over = feed_check(stars)
    print("checks", found or "clean")
    if over:
        sys.exit("impossible stars (%s), refusing to publish" % ", ".join(over))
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
    with open(os.path.join(OUT, "sky", "av.bin"), "wb") as f:
        f.write(sky_dust(stars))
    with open(os.path.join(OUT, "sky", "meta.json"), "w", encoding="utf-8") as f:
        json.dump(meta, f, separators=(",", ":"))
    print("ok stars=%d shards=%d index=%d bytes in %.0fs" % (len(stars), len(shards), os.path.getsize(os.path.join(OUT, "index.txt.gz")), time.time() - t0))


if __name__ == "__main__":
    main()
