# =============================================================================
# Lachua (GUAC-24A-1G, GUAC-29A-1G)
#   core photo | magnetic susceptibility | mean grain size | clr of 10 XRF
#   elements | XRF log-ratios (incl. carbonate vs detrital enrichment), with
#   every event shaded in its event colour
#
# INPUT FILES (nothing is typed into this code; found by words in the name):
#   1. GUAC-24A-1G-1_RepoOG.xlsx, GUAC-29A-1G-1_RepoOG.xlsx   XRF counts
#   2. GUAC-24A_grain size.xlsx, GUAC-29A grain size.xlsx     raw Malvern
#      tables (the Folk & Ward mean is calculated here), or statistics tables
#      with 'Sample' and 'Mean_phi'
#   3. GUAC_MSCL_XYZ_24A-29A.xlsx (or the MSCL .csv)          magnetic susc.
#   4. Lachua_Graine_Siza_Samples_N_Events_with_Ages.xlsx    events + ages
#   5. Lachua_Varve_counts.xlsx                              depth axis range
#   6. GUAC-24A-1G-1-W.jpg, GUAC-29A-1G-1-W.jpg              core photos, as
#      scanned, with the ruler
#
# OUTPUT, for each core (PNG 300 dpi + vector PDF):
#   <core>_photo_MS_GS_XRF_events : event bands + event labels with ages
#   <core>_photo_MS_GS_XRF_lines  : the same without event bands
#   <core>_photo_check            : photo with a red line every 10 cm (must
#                                   sit on the ruler's 10 cm marks)
#
# PANELS, left to right
#   Core photo | MS (SI x 10^-5) | Mean grain size (phi, reversed: coarser to
#   the right) | clr: Mn | Al Si K Ti Fe Zr | Ca Sr S |
#   log-ratios: ln(Mn/Fe) ln(Ti/Ca) ln(Zr/K) |
#   carbonate enrichment: ln(Ca/Ti) ln(Ca/Rb) |
#   detrital enrichment : ln(Zr/Rb) ln(Rb/Al) ln(Rb/Sr)
#
# THE RULES
#   * depth axis of each core: first -> last 'Depth (in core)' in the varve file
#   * SAME SCALES IN BOTH CORES: 1 cm of paper per 1 cm of core for the photo
#     and every panel, and for each panel the same width, x range and tick
#     numbers in 24A and 29A (checked by check_same_scales before saving).
#     Different sampling steps (MS and XRF every 5 mm, grain size as sampled)
#     are drawn at their own depths on that one depth scale.
#   * all text 24 pt
#   * MS: one line through every measurement; GS and XRF: a dot at every sample
#   * clr = ln(x) - mean ln(x) over the 10 elements (Bertrand et al. 2024);
#     log-ratios = ln(a/b) of raw counts; a zero count is replaced by half the
#     smallest non-zero count of that element (printed when it happens)
#   * the figure is checked against the data after drawing (every point of
#     every panel, photo placement, depth scale, widths, 24 pt, every event
#     labelled); any problem stops the script
#
# References
#   clr        : Bertrand et al. (2024) Earth-Sci. Rev. 249, 104639
#   grain size : Folk & Ward (1957) J. Sediment. Petrol. 27, 3-26
# =============================================================================
import os, re, glob, sys
import numpy as np
import pandas as pd
import matplotlib
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator, MultipleLocator, AutoMinorLocator
from PIL import Image

Image.MAX_IMAGE_PIXELS = None    # core photos are very tall scans

# =============================================================================
# SETTINGS - the only lines you should need to change
# =============================================================================
DATA_DIR = '/content'            # where the input files are (Colab default)
OUT_DIR  = '/content/figures'    # where the figures are written

FILE_WORDS = {
    'events': ['Events', 'Ages'],
    'varves': ['Varve', 'counts'],
    'ms':     ['MSCL'],
    'GUAC-24A': dict(xrf=['24A', 'RepoOG'],
                     gs=[['24A', 'FolkWard'], ['24A', 'grain', 'size']]),
    'GUAC-29A': dict(xrf=['29A', 'RepoOG'],
                     gs=[['29A', 'FolkWard'], ['29A', 'grain', 'size']]),
}
CORE_IDS = {'GUAC-24A': 'GUAC-24A-1G-1',      # names in the varve file
            'GUAC-29A': 'GUAC-29A-1G-1'}
MS_CORE_PREFIX = {'GUAC-24A': 'GUAC-24A-1G',  # start of 'Section' in the MSCL
                  'GUAC-29A': 'GUAC-29A-1G'}  # file (e.g. GUAC-29A-1G-1-A)

# ---- CORE PHOTOS (same values as the V7 notebook) ----------------------------
# first_cm, last_cm: ruler depth at the photo's first and last pixel along the
# core, measured from the ruler's 10 cm blocks (29A 19.90 px/cm, 24A 18.95
# px/cm). across: part of the photo's width kept (drops the ruler strip).
# The photo file must have the core name and NOT 'RepoOG' etc.: it is found
# among image files only.
PHOTOS = {
    'GUAC-24A': dict(words=['24A'], rotate='auto', first_cm=0.00, last_cm=105.54,
                     across=(0.22, 0.96)),
    'GUAC-29A': dict(words=['29A'], rotate='auto', first_cm=0.00, last_cm=100.52,
                     across=(0.22, 0.84)),
}
PHOTO_EXT = ('.jpg', '.jpeg', '.png', '.tif', '.tiff')
PHOTO_MAX_ROWS = 6000

# ---- COLUMN NAMES, exactly as written in your files --------------------------
XRF_DEPTH_COL   = 'Section Depth (cm)'
GS_SAMPLE_COL   = 'Sample'
GS_MEAN_COL     = 'Mean_phi'
GS_SIZE_COL     = 'Size Classes'
GS_MIN_SIZE_UM  = 0.8            # as in V7 (reproduces your FolkWard_Stats.csv)
VARVE_DEPTH_COL = 'Depth (in core)'
MS_SECTION_COL  = 'Section'
MS_DEPTH_COL    = 'Section Depth'
MS_COL          = 'Magnetic Susceptibility'
MS_UNIT         = 'SI x 10^-5'   # used only if the file has no units row

# ---- XRF ---------------------------------------------------------------------
CLR_GROUPS = [
    ('Redox',                 ['Mn']),
    ('Lithogenic (detrital)', ['Al', 'Si', 'K', 'Ti', 'Fe', 'Zr']),
    ('Authigenic',            ['Ca', 'Sr', 'S']),
]
CLR_ELEMENTS = [el for _, els in CLR_GROUPS for el in els]
# ln(a/b) of raw counts, drawn as groups of panels (group name, ratios)
RATIO_GROUPS = [
    ('Log-ratios',           [('Mn', 'Fe'), ('Ti', 'Ca'), ('Zr', 'K')]),
    ('Carbonate enrichment', [('Ca', 'Ti'), ('Ca', 'Rb')]),
    ('Detrital enrichment',  [('Zr', 'Rb'), ('Rb', 'Al'), ('Rb', 'Sr')]),
]
RATIOS = [r for _, rs in RATIO_GROUPS for r in rs]

# ---- COLOURS -----------------------------------------------------------------
ELEMENT_COLORS = {'Si': '#4299e1', 'K': '#dd6b20', 'Ca': '#2b6cb0', 'Ti': '#2c7a7b',
                  'Mn': '#38a169', 'Fe': '#c05621', 'Sr': '#805ad5', 'Zr': '#b83280',
                  'S': '#975a16', 'Al': '#5a67d8'}
RATIO_COLORS = {('Mn', 'Fe'): '#2f855a', ('Ti', 'Ca'): '#285e61',
                ('Zr', 'K'): '#97266d',
                ('Ca', 'Ti'): '#2b6cb0', ('Ca', 'Rb'): '#2c5282',      # carbonate
                ('Zr', 'Rb'): '#b83280', ('Rb', 'Al'): '#9c4221',      # detrital
                ('Rb', 'Sr'): '#744210'}
MS_COLOR = '#2d3748'
GS_COLOR = '#4a5568'
_TABLE = ['#f6a362', '#2a9f8f', '#ebc56b', '#6e8fae',     # your event colour
          '#e97053', '#8bb37d', '#b5848f', '#9d8bba']     # table (repeats by 8)
EVENT_COLORS = {e: _TABLE[(e - 1) % 8] for e in range(1, 21)}
BAND_ALPHA = 0.30

# ---- SIZE --------------------------------------------------------------------
FONT_PT       = 24
DEPTH_SCALE   = 1.0              # cm on paper per 1 cm of core
PHOTO_W_CM    = 5.0
PANEL_W_CM    = 6.5
PANEL_GAP_CM  = 1.2
MIN_LABEL_GAP_CM = 0.3
LABEL_W_CM    = 11.0
LEFT_CM       = 4.5
TOP_CM        = 8.5
BOTTOM_CM     = 1.5
DEPTH_MAJOR_CM = 5
DEPTH_MINOR_CM = 0.5
DPI = 300

matplotlib.rcParams.update({
    'font.family': 'sans-serif',
    'font.sans-serif': ['Arial', 'Helvetica', 'Liberation Sans', 'DejaVu Sans'],
    'font.size': FONT_PT, 'axes.labelsize': FONT_PT, 'axes.titlesize': FONT_PT,
    'xtick.labelsize': FONT_PT, 'ytick.labelsize': FONT_PT,
    'axes.linewidth': 2.0,
    'xtick.major.width': 2.0, 'ytick.major.width': 2.0,
    'xtick.minor.width': 1.4, 'ytick.minor.width': 1.4,
    'xtick.major.size': 10, 'ytick.major.size': 10,
    'xtick.minor.size': 5, 'ytick.minor.size': 5,
    'xtick.major.pad': 6, 'ytick.major.pad': 6,
    'xtick.direction': 'out', 'ytick.direction': 'out',
    'mathtext.default': 'regular',
    'pdf.fonttype': 42, 'ps.fonttype': 42,
    'axes.grid': False,
})
CM = 1 / 2.54
LINE_W = 2.0
DOT_SIZE = 5.0


# =============================================================================
# FILES
# =============================================================================
def _norm(s):
    return re.sub(r'[^a-z0-9]', '', str(s).lower())


def find_file(words, ext=('.csv', '.xlsx', '.xls')):
    """Newest file in DATA_DIR with one of these extensions whose name has every
    word. A list of word lists is tried in order."""
    if words and isinstance(words[0], (list, tuple)):
        for one in words:
            hit = find_file(one, ext)
            if hit:
                return hit
        return None
    hits = [f for f in glob.glob(os.path.join(DATA_DIR, '*'))
            if f.lower().endswith(ext)
            and all(_norm(w) in _norm(os.path.basename(f)) for w in words)]
    return max(hits, key=os.path.getmtime) if hits else None


def needed():
    tab = ('.xlsx', '.xls', '.csv')
    out = [('event table', FILE_WORDS['events'], tab),
           ('varve counts', FILE_WORDS['varves'], tab),
           ('MSCL (magnetic susceptibility)', FILE_WORDS['ms'], tab)]
    for core in CORE_IDS:
        out.append((f'{core} XRF', FILE_WORDS[core]['xrf'], tab))
        out.append((f'{core} grain size', FILE_WORDS[core]['gs'], tab))
        out.append((f'{core} photo', PHOTOS[core]['words'], PHOTO_EXT))
    return out


def ensure_files():
    if all(find_file(w, e) for _, w, e in needed()):
        return
    try:
        from google.colab import files
        print('Upload 9 files: 2 XRF RepoOG, 2 grain size, the MSCL file, the event '
              'table, the varve counts, 2 core photos')
        for name, data in files.upload().items():
            with open(os.path.join(DATA_DIR, name), 'wb') as fh:
                fh.write(data)
    except ImportError:
        pass
    missing = [d for d, w, e in needed() if not find_file(w, e)]
    if missing:
        raise FileNotFoundError(f'Missing in {DATA_DIR}: {missing}')


def read_table(path, **kw):
    return pd.read_excel(path, **kw) if path.lower().endswith(('.xlsx', '.xls')) \
        else pd.read_csv(path, encoding='utf-8-sig', **kw)


def interval_depth(text):
    """'15.5 - 16cm' -> 15.75 ; '16.5-17.0cm-G2' -> 16.75 ; '13.0cm' -> 13.0"""
    numbers = re.findall(r'\d+(?:\.\d+)?', str(text).split('cm')[0])[:2]
    return float(np.mean([float(n) for n in numbers])) if numbers else np.nan


# =============================================================================
# STEP 1 - EVENTS
# =============================================================================
def read_events(path):
    df = read_table(path)
    need = ['age_CE', 'age_unc', 'event']
    for tag in ('24A', '29A'):
        need += [f'in_{tag}', f'{tag}_top_cm', f'{tag}_base_cm']
    missing = [c for c in need if c not in df.columns]
    if missing:
        raise KeyError(f'Event file is missing columns {missing}. Found {list(df.columns)}')
    events = {}
    for core in CORE_IDS:
        tag = core.split('-')[1]
        rows = []
        for _, r in df.iterrows():
            top, base = r[f'{tag}_top_cm'], r[f'{tag}_base_cm']
            if str(r[f'in_{tag}']).strip().lower() != 'yes' or pd.isna(top) or pd.isna(base):
                continue
            rows.append(dict(event=int(re.search(r'\d+', str(r['event'])).group()),
                             top=float(top), base=float(base),
                             age=float(r['age_CE']), unc=float(r['age_unc'])))
        events[core] = pd.DataFrame(rows).sort_values('top').reset_index(drop=True)
        print(f'{core}: {len(rows)} events in the event file')
    return events


# =============================================================================
# STEP 2 - DEPTH RANGE FROM THE VARVE FILE
# =============================================================================
def read_core_range(path, core_id):
    raw = read_table(path, header=None)
    hit = [(r, c) for r in range(min(5, len(raw))) for c in range(raw.shape[1])
           if str(raw.iat[r, c]).strip() == core_id]
    if not hit:
        raise KeyError(f'{core_id} not found in {os.path.basename(path)}')
    r0, c0 = hit[0]
    header = [str(v).strip() for v in raw.iloc[r0 + 1, c0:c0 + 4]]
    if VARVE_DEPTH_COL not in header:
        raise KeyError(f'No "{VARVE_DEPTH_COL}" column under {core_id}. Found {header}')
    col = c0 + header.index(VARVE_DEPTH_COL)
    depth = pd.to_numeric(raw.iloc[r0 + 2:, col], errors='coerce').dropna()
    if not depth.is_monotonic_increasing:
        raise ValueError(f'{core_id}: varve depths are not in increasing order')
    return float(depth.iloc[0]), float(depth.iloc[-1])


# =============================================================================
# STEP 3 - MAGNETIC SUSCEPTIBILITY
# =============================================================================
def _sheets(path):
    if path.lower().endswith(('.xlsx', '.xls')):
        return pd.read_excel(path, sheet_name=None, header=None)
    return {'csv': pd.read_csv(path, header=None, low_memory=False,
                               encoding='utf-8-sig')}


def read_ms(path, prefix):
    """MS of one core from the MSCL file: rows whose 'Section' starts with
    prefix (one section per core). Returns (depth/ms table, unit)."""
    found = []
    for name, raw in _sheets(path).items():
        raw = raw.dropna(how='all')
        rows = [i for i in range(min(10, len(raw)))
                if {MS_DEPTH_COL, MS_COL} <= {str(v).strip() for v in raw.iloc[i]}]
        if not rows:
            continue
        h = rows[0]
        cols = [str(v).strip() for v in raw.iloc[h]]
        body = raw.iloc[h + 1:]
        unit = None
        first = body.iloc[0, cols.index(MS_DEPTH_COL)] if len(body) else None
        if len(body) and pd.isna(pd.to_numeric(first, errors='coerce')) and not pd.isna(first):
            u = body.iloc[0, cols.index(MS_COL)]       # a units row
            unit = None if pd.isna(u) else str(u).strip()
            body = body.iloc[1:]
        body = body.set_axis(cols, axis=1)
        if MS_SECTION_COL not in cols:
            continue
        sec = body[MS_SECTION_COL].astype(str).str.strip()
        body = body[(sec == prefix) | sec.str.startswith(prefix + '-')]
        if body.empty:
            continue
        sections = body[MS_SECTION_COL].astype(str).str.strip().unique().tolist()
        if len(sections) != 1:
            raise ValueError(f'{prefix} has {len(sections)} sections {sections}; '
                             f'this script expects one section per core')
        found.append((body, unit, f'sheet "{name}", section {sections[0]}'))
    if len(found) != 1:
        raise ValueError(f'{prefix}: found in {len(found)} places in '
                         f'{os.path.basename(path)} (need exactly 1)')
    body, unit, source = found[0]
    if unit is None:
        unit = MS_UNIT
        print(f'   MS: no units row in the file; using MS_UNIT = "{MS_UNIT}"')
    d = pd.DataFrame({'depth': pd.to_numeric(body[MS_DEPTH_COL], errors='coerce'),
                      'ms': pd.to_numeric(body[MS_COL], errors='coerce')})
    empty = d[d.ms.isna() & d.depth.notna()]
    if len(empty):
        print(f'   MS: {len(empty)} depths without a value '
              f'({empty.depth.min():g}-{empty.depth.max():g} cm) left out')
    d = d.dropna().sort_values('depth').reset_index(drop=True)
    if d.depth.duplicated().any():
        raise ValueError(f'{prefix}: the same MS depth appears twice ({source})')
    print(f'   MS         : {source}')
    return d, unit


# =============================================================================
# STEP 4 - XRF: clr and log-ratios
# =============================================================================
def clr(counts):
    L = np.log(counts)
    return L - L.mean(axis=1, keepdims=True)


def read_xrf(path):
    df = read_table(path)
    df.columns = [str(c).strip() for c in df.columns]
    elements = list(dict.fromkeys(CLR_ELEMENTS + [e for p in RATIOS for e in p]))
    missing = [c for c in [XRF_DEPTH_COL] + elements if c not in df.columns]
    if missing:
        raise KeyError(f'{os.path.basename(path)} is missing columns {missing}')
    d = df[[XRF_DEPTH_COL] + elements].apply(pd.to_numeric, errors='coerce')
    d = d.rename(columns={XRF_DEPTH_COL: 'depth'}).dropna()
    d = d.groupby('depth', as_index=False).mean()       # repeat scans -> mean
    for e in elements:
        zero = d[e] <= 0
        if zero.any():
            half = d.loc[~zero, e].min() / 2
            print(f'   {e}: {zero.sum()} zero count(s) replaced by {half:g}')
            d.loc[zero, e] = half
    C = clr(d[CLR_ELEMENTS].to_numpy(float))
    assert np.abs(C.sum(axis=1)).max() < 1e-9          # clr rows sum to 0
    for i, e in enumerate(CLR_ELEMENTS):
        d[f'{e}_clr'] = C[:, i]
    for a, b in RATIOS:
        d[f'ln_{a}_{b}'] = np.log(d[a] / d[b])
    return d.sort_values('depth').reset_index(drop=True)


# =============================================================================
# STEP 5 - GRAIN SIZE (Folk & Ward mean, phi)
# =============================================================================
def folk_ward_mean_phi(sizes_um, volume):
    """Mz = (phi16 + phi50 + phi84) / 3 from the cumulative curve (as in V7)."""
    keep = sizes_um >= GS_MIN_SIZE_UM
    s, v = sizes_um[keep], np.nan_to_num(volume[keep])
    if v.sum() <= 0:
        return np.nan
    ratio = np.exp(np.mean(np.diff(np.log(s))))
    order = np.argsort(-s)                           # coarse -> fine
    v = v[order] / v.sum() * 100
    cum = np.r_[0, np.cumsum(v)]
    phi = np.r_[-np.log2(s[order][0] * ratio / 1000), -np.log2(s[order] / 1000)]
    return float(np.mean([np.interp(p, cum, phi) for p in (16, 50, 84)]))


def _malvern(raw, name):
    first = raw.iloc[:, 0].astype(str).str.strip()
    hits = first[first.str.startswith(GS_SIZE_COL)].index
    if len(hits) == 0:
        return None
    h = raw.index.get_loc(hits[0])
    if h == 0:
        return None
    sizes = pd.to_numeric(raw.iloc[h + 1:, 0], errors='coerce')
    ok = sizes.notna().to_numpy()
    s = sizes.to_numpy()[ok].astype(float)
    if len(s) < 10 or np.any(np.diff(s) <= 0):
        raise ValueError(f'sheet "{name}": the size classes are not rising numbers')
    rows = []
    for j in range(1, raw.shape[1]):
        label = raw.iat[h - 1, j]
        if pd.isna(label) or 'volume' not in str(raw.iat[h, j]).lower():
            continue
        vol = pd.to_numeric(raw.iloc[h + 1:, j], errors='coerce').to_numpy()[ok].astype(float)
        rows.append(dict(sample=str(label).strip(), depth=interval_depth(label),
                         phi=folk_ward_mean_phi(s, vol)))
    d = pd.DataFrame(rows)
    empty = d[d.phi.isna() | d.depth.isna()]
    if len(empty):
        print(f'   ! {len(empty)} samples left out (no distribution or no depth): '
              f'{empty["sample"].tolist()}')
    print(f'   grain size : raw Malvern sheet "{name}", {len(d)} samples, '
          f'Folk & Ward mean calculated')
    return d.dropna()[['depth', 'phi']]


def read_grain_size(path):
    if path.lower().endswith(('.xlsx', '.xls')):
        sheets = pd.read_excel(path, sheet_name=None, header=None)
    else:
        sheets = {'csv': pd.read_csv(path, header=None, encoding='utf-8-sig')}
    for name, raw in sheets.items():
        raw = raw.dropna(how='all')
        for i in range(min(15, len(raw))):
            cols = [str(v).strip() for v in raw.iloc[i]]
            if GS_SAMPLE_COL in cols and GS_MEAN_COL in cols:
                body = raw.iloc[i + 1:].set_axis(cols, axis=1)
                d = pd.DataFrame({
                    'depth': body[GS_SAMPLE_COL].map(interval_depth),
                    'phi': pd.to_numeric(body[GS_MEAN_COL], errors='coerce')}).dropna()
                if len(d):
                    print(f'   grain size : statistics sheet "{name}"')
                    return d.groupby('depth', as_index=False).mean()
        d = _malvern(raw, name)
        if d is not None and len(d):
            return d.groupby('depth', as_index=False).mean()   # repeats -> mean
    raise KeyError(f'{os.path.basename(path)}: no "{GS_MEAN_COL}" column and no raw '
                   f'Malvern table ("{GS_SIZE_COL}" in the first column)')


# =============================================================================
# STEP 6 - CORE PHOTO
# =============================================================================
def read_photo(path, rotate='auto', across=(0.0, 1.0)):
    img = Image.open(path).convert('RGB')
    w, h = img.size
    if rotate == 'auto':
        rotate = 'left_top' if w > h else 'none'
    if rotate == 'left_top':
        img = img.transpose(Image.ROTATE_270)
    elif rotate == 'right_top':
        img = img.transpose(Image.ROTATE_90)
    full = img
    w, h = img.size
    img = img.crop((round(across[0] * w), 0, round(across[1] * w), h))
    if h > PHOTO_MAX_ROWS:
        f = PHOTO_MAX_ROWS / h
        img = img.resize((max(1, round(img.size[0] * f)), PHOTO_MAX_ROWS), Image.LANCZOS)
        full = full.resize((max(1, round(full.size[0] * f)), PHOTO_MAX_ROWS), Image.LANCZOS)
    return np.asarray(img), np.asarray(full)


def save_photo_check(core, full, photo_depths, across, depth_range):
    top, bottom = photo_depths
    h_px, w_px = full.shape[:2]
    fig_h = 40.0
    fig_w = max(6.0, fig_h * w_px / h_px) + 4.0
    fig = plt.figure(figsize=(fig_w * CM, (fig_h + 3) * CM))
    ax = fig.add_axes([3.0 / fig_w, 1.0 / (fig_h + 3), (fig_w - 4.0) / fig_w,
                       fig_h / (fig_h + 3)])
    ax.imshow(full, extent=[0, 1, bottom, top], aspect='auto')
    for d in np.arange(np.ceil(top / 10) * 10, bottom + 1e-9, 10):
        ax.axhline(d, color='red', lw=1.0)
    ax.axvspan(across[0], across[1], fill=False, ec='cyan', lw=2)
    for y in depth_range:
        ax.axhline(y, color='cyan', lw=1.5, ls='--')
    ax.set_ylim(bottom, top)
    ax.set_xticks([])
    ax.yaxis.set_major_locator(MultipleLocator(10))
    ax.tick_params(labelsize=10)
    ax.set_title(f'{core}\nred: every 10 cm\ncyan: part used', fontsize=10)
    name = os.path.join(OUT_DIR, f'{core}_photo_check.png')
    fig.savefig(name, dpi=200)
    plt.close(fig)
    return name


# =============================================================================
# STEP 7 - DRAWING
# =============================================================================
def in_range(depth, top, bottom):
    return (depth >= top - 1e-9) & (depth <= bottom + 1e-9)


def darker(color, f=0.72):
    r, g, b = matplotlib.colors.to_rgb(color)
    return (r * f, g * f, b * f)


def ms_label(unit):
    u = re.sub(r'x\s*10\^(-?\d+)', r'$\\times\\,10^{\1}$', unit)
    return f'MS\n({u})'


def panel_list(ms_unit):
    panels = [dict(key='ms', data='ms', col='ms', label=ms_label(ms_unit),
                   color=MS_COLOR, group='Physical', dots=False),
              dict(key='phi', data='gs', col='phi', label='Mean grain\nsize (φ)',
                   color=GS_COLOR, group='Physical', reverse=True, dots=True)]
    for group, els in CLR_GROUPS:
        for el in els:
            panels.append(dict(key=f'{el}_clr', data='xrf', col=f'{el}_clr',
                               label=f'{el}\n(clr)', color=ELEMENT_COLORS[el],
                               group=group, dots=True))
    for group, rs in RATIO_GROUPS:
        for a, b in rs:
            panels.append(dict(key=f'ln_{a}_{b}', data='xrf', col=f'ln_{a}_{b}',
                               label=f'ln({a}/{b})', color=RATIO_COLORS[(a, b)],
                               group=group, dots=True))
    return panels


def panel_points(df, col, top, bottom):
    d = df.loc[in_range(df.depth, top, bottom), ['depth', col]].dropna()
    return d.sort_values('depth')


def shown_ticks(ax, renderer):
    """Boxes of the tick numbers that are inside the panel's x range."""
    lo, hi = sorted(ax.get_xlim())
    return sorted((t.get_window_extent(renderer) for t, v in
                   zip(ax.get_xticklabels(), ax.get_xticks())
                   if t.get_text() and lo - 1e-9 <= v <= hi + 1e-9),
                  key=lambda b: b.x0)


def own_ticks_crowded(ax, fig):
    b = shown_ticks(ax, fig.canvas.get_renderer())
    gap = MIN_LABEL_GAP_CM * CM * fig.dpi
    return any(b2.x0 - b1.x1 < gap for b1, b2 in zip(b, b[1:]))


def draw_core(core, data, photo, photo_depths, ev, panels, xlims, depth_range,
              with_events):
    top, bottom = depth_range
    n = len(panels)
    plot_h = (bottom - top) * DEPTH_SCALE
    lefts = [LEFT_CM + PHOTO_W_CM + PANEL_GAP_CM + i * (PANEL_W_CM + PANEL_GAP_CM)
             for i in range(n)]
    fig_w = lefts[-1] + PANEL_W_CM + (LABEL_W_CM if with_events else 1.0)
    fig_h = TOP_CM + plot_h + BOTTOM_CM
    fig = plt.figure(figsize=(fig_w * CM, fig_h * CM))
    frac = lambda x, y, w, h: [x / fig_w, y / fig_h, w / fig_w, h / fig_h]

    pax = fig.add_axes(frac(LEFT_CM, BOTTOM_CM, PHOTO_W_CM, plot_h))
    pax.imshow(photo, extent=[0, 1, photo_depths[1], photo_depths[0]],
               aspect='auto', interpolation='lanczos')
    pax.set_ylim(bottom, top)
    pax.set_xlim(0, 1)
    pax.set_xticks([])
    pax.xaxis.set_label_position('top')
    pax.set_xlabel('Core\nphoto', labelpad=12, fontweight='bold')
    pax.spines[['top', 'right', 'bottom']].set_visible(False)
    pax.yaxis.set_major_locator(MultipleLocator(DEPTH_MAJOR_CM))
    pax.yaxis.set_minor_locator(MultipleLocator(DEPTH_MINOR_CM))
    pax.set_ylabel('Depth (cm)', labelpad=10)
    if with_events:                       # thin event-colour strip on the photo
        for _, e in ev.iterrows():
            pax.axhspan(e.top, e.base, xmin=0.0, xmax=0.06,
                        color=EVENT_COLORS[int(e.event)], lw=0, zorder=3)

    axes = []
    for i, p in enumerate(panels):
        ax = fig.add_axes(frac(lefts[i], BOTTOM_CM, PANEL_W_CM, plot_h), sharey=pax)
        axes.append(ax)
        if with_events:
            for _, e in ev.iterrows():
                ax.axhspan(e.top, e.base, color=EVENT_COLORS[int(e.event)],
                           alpha=BAND_ALPHA, lw=0, zorder=0)
            for y in sorted(set(np.round(np.r_[ev.top, ev.base], 3))):
                ax.axhline(y, color='0.3', lw=1.2, ls=(0, (5, 3)), zorder=1)
        d = panel_points(data[p['data']], p['col'], top, bottom)
        if p['dots']:
            ax.plot(d[p['col']], d.depth, '-', color=p['color'], lw=LINE_W,
                    marker='o', ms=DOT_SIZE, mfc=p['color'], mec='white', mew=0.6,
                    zorder=3, gid='data')
        else:
            ax.plot(d[p['col']], d.depth, '-', color=p['color'], lw=LINE_W,
                    zorder=3, gid='data')
        lo, hi = xlims[p['key']]
        pad = 0.08 * (hi - lo) if hi > lo else 1.0
        lo, hi = lo - pad, hi + pad
        ax.set_xlim((hi, lo) if p.get('reverse') else (lo, hi))
        ax.xaxis.set_major_locator(MaxNLocator(3, steps=[1, 2, 5, 10]))
        ax.xaxis.set_minor_locator(AutoMinorLocator(2))
        ax.xaxis.tick_top()
        ax.xaxis.set_label_position('top')
        ax.set_xlabel(p['label'], labelpad=12, fontweight='bold')
        ax.spines[['bottom', 'right', 'left']].set_visible(False)
        ax.tick_params(axis='y', which='both', left=False, labelleft=False)

    # a panel whose own tick numbers touch gets fewer numbers
    fig.canvas.draw()
    for ax in axes:
        if own_ticks_crowded(ax, fig):
            lo, hi = sorted(ax.get_xlim())
            vals = [v for v in ax.get_xticks() if lo - 1e-9 <= v <= hi + 1e-9]
            ax.xaxis.set_major_locator(matplotlib.ticker.FixedLocator(vals[::2]))
            ax.xaxis.set_minor_locator(matplotlib.ticker.FixedLocator(vals[1::2]))
    fig.canvas.draw()

    # group names with a line above the panels
    label_tops = max(a.xaxis.label.get_window_extent().y1 for a in axes + [pax])
    y_line = label_tops / fig.dpi / CM + 0.6
    groups = []
    for ax, p in zip(axes, panels):
        if groups and groups[-1][0] == p['group']:
            groups[-1][1].append(ax)
        else:
            groups.append((p['group'], [ax]))
    for name, axs in groups:
        x0 = axs[0].get_position().x0 + 0.002
        x1 = axs[-1].get_position().x1 - 0.002
        fig.add_artist(plt.Line2D([x0, x1], [y_line / fig_h] * 2, color='k', lw=2,
                                  transform=fig.transFigure))
        fig.text((x0 + x1) / 2, (y_line + 0.3) / fig_h, name, ha='center',
                 va='bottom', fontweight='bold')

    if with_events:
        label_x0 = lefts[-1] + PANEL_W_CM + 0.6
        lab = fig.add_axes(frac(label_x0, BOTTOM_CM, LABEL_W_CM - 0.6, plot_h),
                           sharey=pax)
        lab.axis('off')
        min_gap = 1.15 * FONT_PT / 72 * 2.54 / DEPTH_SCALE
        y_prev = -np.inf
        tr = lab.get_yaxis_transform()
        for _, e in ev.iterrows():
            mid = (e.top + e.base) / 2
            y = max(mid, y_prev + min_gap)
            y_prev = y
            if abs(y - mid) > 0.05:
                lab.plot([0.0, 0.05], [mid, y], color='0.4', lw=1.2,
                         transform=tr, clip_on=False)
            lab.text(0.07, y, f'E{int(e.event):02d}  {e.age:.1f} ± {e.unc:.1f}',
                     color=darker(EVENT_COLORS[int(e.event)]), fontweight='bold',
                     va='center', ha='left', transform=tr, clip_on=False,
                     gid=f'E{int(e.event)}')
        lab.text(0.07, top, 'Event  Age (CE)', fontweight='bold', va='bottom',
                 ha='left', transform=tr)

    fig.text(0.5 / fig_w, 1 - 0.4 / fig_h, core + '-1G',
             fontweight='bold', ha='left', va='top')
    return fig, pax, axes


# =============================================================================
# STEP 8 - CHECK THE DRAWN FIGURE AGAINST THE DATA (stops on any error)
# =============================================================================
def check_figure(core, fig, pax, axes, panels, data, photo_depths, ev,
                 depth_range, with_events):
    problems = []
    top, bottom = depth_range
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    for t in fig.findobj(matplotlib.text.Text):
        if t.get_text().strip() and t.get_visible() and abs(t.get_fontsize() - FONT_PT) > 1e-6:
            problems.append(f'text "{t.get_text()[:20]}" is {t.get_fontsize()} pt')
    fig_w, fig_h = fig.get_size_inches() / CM
    if abs(pax.get_position().width * fig_w - PHOTO_W_CM) > 1e-6:
        problems.append('photo column width')
    img = pax.get_images()[0]
    if img.get_array().shape[0] <= img.get_array().shape[1]:
        problems.append('photo is not upright')
    ext = img.get_extent()
    if (ext[3], ext[2]) != tuple(photo_depths):
        problems.append(f'photo placed at {ext[3]}-{ext[2]} cm, not {photo_depths}')
    if tuple(pax.get_ylim()) != (bottom, top):
        problems.append(f'depth axis {pax.get_ylim()} != varve range {depth_range}')
    counts = {}
    for ax, p in zip(axes, panels):
        name = p['key']
        pos = ax.get_position()
        if abs(pos.width * fig_w - PANEL_W_CM) > 1e-6:
            problems.append(f'{name}: panel width')
        if abs(pos.height * fig_h / (bottom - top) - DEPTH_SCALE) > 1e-6:
            problems.append(f'{name}: depth scale')
        if tuple(ax.get_ylim()) != (bottom, top):
            problems.append(f'{name}: depth axis')
        want = panel_points(data[p['data']], p['col'], top, bottom)
        lines = [l for l in ax.get_lines() if l.get_gid() == 'data']
        if len(want) == 0:
            problems.append(f'{name}: no data inside the depth axis')
        if len(lines) != 1:
            problems.append(f'{name}: {len(lines)} data lines, expected 1')
            continue
        got = np.c_[lines[0].get_ydata(), lines[0].get_xdata()].astype(float)
        if got.shape != want.shape or not np.allclose(got, want.to_numpy(float), atol=1e-12):
            problems.append(f'{name}: drawn points differ from the data')
        lo, hi = sorted(ax.get_xlim())
        if len(want) and (want[p['col']].min() < lo or want[p['col']].max() > hi):
            problems.append(f'{name}: some points fall outside the x range')
        counts[name] = len(want)
    # event bands: one per event, at the event depths, in the event colour
    if with_events:
        for ax, p in zip(axes, panels):
            bands = [pt for pt in ax.patches]
            if len(bands) != len(ev):
                problems.append(f'{p["key"]}: {len(bands)} event bands, {len(ev)} events')
                continue
            for b, (_, e) in zip(bands, ev.iterrows()):
                if isinstance(b, matplotlib.patches.Rectangle):   # matplotlib >= 3.9
                    ys = [b.get_y(), b.get_y() + b.get_height()]
                else:                                             # older: Polygon
                    ys = np.asarray(b.get_xy())[:, 1]
                if not (np.isclose(min(ys), e.top) and np.isclose(max(ys), e.base)):
                    problems.append(f'{p["key"]}: band E{e.event} at {min(ys)}-{max(ys)}')
                if matplotlib.colors.to_hex(b.get_facecolor()[:3]) != EVENT_COLORS[int(e.event)]:
                    problems.append(f'{p["key"]}: band E{e.event} colour')
        labels = {t.get_gid() for t in fig.findobj(matplotlib.text.Text) if t.get_gid()}
        missing = [f'E{e}' for e in ev.event if f'E{e}' not in labels]
        if missing:
            problems.append(f'no label for {missing}')
    # tick numbers must not touch, inside a panel or between neighbours
    shown = lambda ax: shown_ticks(ax, renderer)
    for ax, p in zip(axes, panels):
        if own_ticks_crowded(ax, fig):
            problems.append(f'tick numbers of {p["key"]} touch each other')
        if len(shown(ax)) < 2:
            problems.append(f'{p["key"]}: fewer than 2 tick numbers')
    for (a1, p1), (a2, p2) in zip(zip(axes, panels), zip(axes[1:], panels[1:])):
        b1, b2 = shown(a1), shown(a2)
        if b1 and b2 and min(b.x0 for b in b2) - max(b.x1 for b in b1) < MIN_LABEL_GAP_CM * CM * fig.dpi:
            problems.append(f'tick numbers of {p1["key"]} and {p2["key"]} too close')
    if problems:
        raise AssertionError(f'{core}: ' + '; '.join(problems))
    print(f'   CHECK PASSED ({"events" if with_events else "lines"}): every point matches '
          f'the data (MS {counts["ms"]}, grain size {counts["phi"]}, XRF '
          f'{counts["Mn_clr"]} per panel), {len(ev) if with_events else 0} event bands '
          f'per panel at the right depths and colours, all text {FONT_PT} pt')


def scale_of(fig, pax, axes, panels, depth_range):
    """Everything that sets the scale of one figure: cm of paper per cm of
    core, photo and panel widths (cm), and each panel's x range and labelled
    ticks."""
    fig_w, fig_h = fig.get_size_inches() / CM
    top, bottom = depth_range
    out = {'depth cm per cm': round(pax.get_position().height * fig_h / (bottom - top), 9),
           'photo width cm': round(pax.get_position().width * fig_w, 9)}
    for ax, p in zip(axes, panels):
        lo, hi = ax.get_xlim()
        ticks = [round(v, 9) for v in ax.get_xticks() if min(lo, hi) - 1e-9 <= v <= max(lo, hi) + 1e-9]
        out[p['key']] = (round(lo, 9), round(hi, 9), round(ax.get_position().width * fig_w, 9),
                         tuple(ticks))
    return out


def check_same_scales(scales):
    """Stop unless every core has the same depth scale and, panel by panel,
    the same x range, panel width and tick numbers."""
    (c1, s1), (c2, s2) = list(scales.items())
    bad = [k for k in s1 if s1[k] != s2.get(k)]
    if bad:
        raise AssertionError(f'{c1} and {c2} have different scales in {bad}: '
                             f'{[(s1[k], s2.get(k)) for k in bad]}')
    print(f'   SAME SCALES in {c1} and {c2}: depth {s1["depth cm per cm"]:g} cm per cm '
          f'of core, and the same x range, width and tick numbers in all '
          f'{len(s1) - 2} panels')


def _in_notebook():
    try:
        from IPython import get_ipython
        return get_ipython() is not None
    except ImportError:
        return False


# =============================================================================
# RUN EVERYTHING
# =============================================================================
def main():
    ensure_files()
    os.makedirs(OUT_DIR, exist_ok=True)
    events = read_events(find_file(FILE_WORDS['events']))
    varve_path = find_file(FILE_WORDS['varves'])
    ms_path = find_file(FILE_WORDS['ms'])
    cores, units = {}, set()
    for core in CORE_IDS:
        xp = find_file(FILE_WORDS[core]['xrf'])
        gp = find_file(FILE_WORDS[core]['gs'])
        pp = find_file(PHOTOS[core]['words'], PHOTO_EXT)
        rng = read_core_range(varve_path, CORE_IDS[core])
        print(f'\n{core}\n   files      : {os.path.basename(xp)} | {os.path.basename(gp)}'
              f' | {os.path.basename(ms_path)} | {os.path.basename(pp)}')
        ms, unit = read_ms(ms_path, MS_CORE_PREFIX[core])
        units.add(unit)
        xrf = read_xrf(xp)
        gs = read_grain_size(gp)
        ph = PHOTOS[core]
        photo, full = read_photo(pp, ph['rotate'], ph['across'])
        pdep = (float(ph['first_cm']), float(ph['last_cm']))
        print(f'   depth axis : {rng[0]:g}-{rng[1]:g} cm (varve file)'
              f'\n   samples on the axis: MS {int(in_range(ms.depth, *rng).sum())}, '
              f'grain size {int(in_range(gs.depth, *rng).sum())}, '
              f'XRF {int(in_range(xrf.depth, *rng).sum())}')
        chk = save_photo_check(core, full, pdep, ph['across'], rng)
        print(f'   photo check: {os.path.basename(chk)}')
        cores[core] = dict(data=dict(ms=ms, gs=gs, xrf=xrf), photo=photo, pdep=pdep,
                           ev=events[core], rng=rng)
    if len(units) != 1:
        raise ValueError(f'The two cores have different MS units {units}')
    panels = panel_list(units.pop())

    xlims = {}                           # same x range per panel in both cores
    for p in panels:
        v = pd.concat([panel_points(c['data'][p['data']], p['col'], *c['rng'])[p['col']]
                       for c in cores.values()])
        xlims[p['key']] = (v.min(), v.max())

    for with_events, bg in ((True, 'events'), (False, 'lines')):
        figs, scales = {}, {}
        for core, c in cores.items():                               # draw + check
            fig, pax, axes = draw_core(core, c['data'], c['photo'], c['pdep'], c['ev'],
                                       panels, xlims, c['rng'], with_events)
            check_figure(core, fig, pax, axes, panels, c['data'], c['pdep'], c['ev'],
                         c['rng'], with_events)
            scales[core] = scale_of(fig, pax, axes, panels, c['rng'])
            figs[core] = fig
        check_same_scales(scales)                    # both cores, before saving
        for core, fig in figs.items():                              # save
            name = f'{core}_photo_MS_GS_XRF_{bg}'
            for ext in ('png', 'pdf'):
                fig.savefig(os.path.join(OUT_DIR, f'{name}.{ext}'), dpi=DPI)
            w, h = fig.get_size_inches() / CM
            print(f'   saved {name}.png / .pdf  ({w:.1f} x {h:.1f} cm)')
            if _in_notebook():
                plt.show()
            plt.close(fig)
    print(f'\nAll figures are in {OUT_DIR}')


if __name__ == '__main__' and not _in_notebook():
    if len(sys.argv) > 1:
        DATA_DIR = sys.argv[1]
    if len(sys.argv) > 2:
        OUT_DIR = sys.argv[2]
    main()
