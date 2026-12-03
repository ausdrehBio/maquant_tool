r"""Evidence for DPR sequences in the Laybourn_2024_adapted search (MaxDIA).

Question: which peptides identified by MaxDIA can only come from the DPR entries of
parameter/additional_proteins.fasta (swH1N1_3frame_uniq_*), and do any of them hold up under
filters of increasing strictness? Every filter is reported with the peptides it removes.

The analysis follows ../Bergant_2023_adapted/analysis_of_results/scripts/dpr_evidence.py (DDA),
adapted to DIA in three points:
- every MaxDIA identification is a match of library fragment ions in a wide isolation window;
  there are no MS/MS spectra per peptide, no match between runs and no second-peptide search.
  MaxDIA reports each precursor that passes the experiment-wide 1% FDR in every run where its
  q-value is below diaTransferQvalue (0.9), so a row in evidence.txt is no identification in that
  run by itself. The filter "detected in a run" replaces Bergant's "MS/MS" and "main search".
- MaxDIA writes no decoys to the output tables, so decoys cannot be followed through the
  filters. Negative-control runs take their place: DPR-specific peptides detected only in
  huH1N1 runs (16 runs, as many as swH1N1) or only in control runs go through the same filters
  with the groups swapped; what survives estimates how many swH1N1-only peptides survive by
  chance. Unlike decoys, these controls also catch false matches of host spectra.
- the library predicted from the FASTA files holds no modified peptides (the output has
  unmodified peptides only, although oxidation, acetylation and deamidation are set as variable
  modifications; counted in answers.md), so Bergant's two deamidation filters have
  nothing to act on. In their place, a sequence check: a DPR-specific peptide that becomes a
  canonical sequence when D is read as deamidated N and E as deamidated Q may be the spectrum of
  a deamidated canonical peptide, which this library cannot explain otherwise.

Inputs (read only):
- results/combined/txt/: peptides.txt, evidence.txt, proteinGroups.txt, parameters.txt,
  modificationSpecificPeptides.txt
- parameter/additional_proteins.fasta, parameter/viral_proteins.fasta, parameter/design.txt,
  results/run_info.txt
- the pig FASTA from data/ of this project or of ../Laybourn_2024; MaxQuant's contaminants.fasta
  from MaxQuant_v.2.9.0/ at the repository root; their SHA-256 must match results/run_info.txt
- optional: ../Laybourn_2024/results/combined/txt/ (the same search without the additional
  file, same 44 runs), for the side effects on the canonical viral proteins
Outputs: analysis_of_results/answers.md (in git); figures/ and tables/ (not in git), including
tables/dpr_evidence.tsv and tables/baseline_viral_evidence.tsv, caches of the evidence.txt rows
needed (evidence.txt is 1.6 GB). Paths are printed relative to the project folder. Redirects:
DPR_TXT_DIR, DPR_OUT_DIR, DPR_BASELINE_TXT_DIR.

Definitions:
- DPR entry: an entry swH1N1_3frame_uniq_* of additional_proteins.fasta (derived from deletion
  variants of the swH1N1 genome). Canonical sequences: the pig proteome, the swH1N1 and huH1N1
  proteins of viral_proteins.fasta and MaxQuant's contaminants.
- tryptic peptides: Trypsin/P, up to 2 missed cleavages, with and without the protein N-terminal
  Met; the search space keeps those with at least "Min. peptide Length" residues and at most
  "Max. peptide mass [Da]" (parameters.txt).
- DPR-specific peptide: a peptide of peptides.txt (MaxDIA's experiment-wide 1% FDR) that is a
  tryptic peptide of at least one DPR entry and occurs nowhere in a canonical sequence (I = L).
  The mapping comes from the FASTA files, not from the protein columns of peptides.txt.
- viral peptide: a peptide that occurs in a viral protein and in no pig or contaminant sequence;
  by strain: swH1N1, huH1N1, or both.
- detection in a run: an evidence.txt row with q-value <= 0.01 and PEP <= 0.1, the run-level
  rule of ../Laybourn_2024/analysis_of_results (Spectronaut's precursor q-value default and the
  authors' precursor PEP cutoff).
- groups (from the experiment names <tissue>_<group>_p<pig>): ctr = mock-inoculated (12 runs),
  sw = swH1N1 (16), hu = huH1N1 (16); tissues UT and LT.
- origin (a description, not a filter), from the swH1N1 proteins: junction (begins in one viral
  sequence and ends in another or in a distant part of the same one, each side >= 5 residues),
  frame continuation (one end matches >= 5 residues of a viral sequence, the rest is new),
  substitution (differs from a viral sequence in one residue), no viral anchor.
- filters, applied in the order of FILTERS below; level Lk keeps the peptides that pass the
  first k filters; "lost at" is the first filter a peptide fails. The controls run through the
  same filters with the two group filters replaced by "not in" the other two groups.

Usage (from any directory):  python3 <path to>/scripts/dpr_evidence.py
"""
import hashlib
import os
import platform
import re
import sys
import time
from collections import defaultdict
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

# ---------------------------------------------------------------- paths
SCRIPTS_DIR = Path(__file__).resolve().parent
ANALYSIS_DIR = SCRIPTS_DIR.parent
PROJECT_DIR = ANALYSIS_DIR.parent
REPO_DIR = PROJECT_DIR.parent.parent
BASELINE_DIR = PROJECT_DIR.parent / "Laybourn_2024"
TXT_DIR = Path(os.environ.get("DPR_TXT_DIR", PROJECT_DIR / "results" / "combined" / "txt"))
OUT_DIR = Path(os.environ.get("DPR_OUT_DIR", ANALYSIS_DIR))
FIG_DIR = OUT_DIR / "figures"
TABLE_DIR = OUT_DIR / "tables"
BASELINE_TXT = Path(os.environ.get("DPR_BASELINE_TXT_DIR",
                                   BASELINE_DIR / "results" / "combined" / "txt"))
OWN_FASTA = PROJECT_DIR / "parameter" / "additional_proteins.fasta"
VIRAL_FASTA = PROJECT_DIR / "parameter" / "viral_proteins.fasta"
DESIGN = PROJECT_DIR / "parameter" / "design.txt"
RUN_INFO = PROJECT_DIR / "results" / "run_info.txt"
PIG_FASTA = "uniprot-proteom_3AUP000008227_reviewed_3Ano.fasta"
DATA_DIRS = [PROJECT_DIR / "data", BASELINE_DIR / "data"]
CONTAMINANTS = REPO_DIR / "MaxQuant_v.2.9.0" / "bin" / "conf" / "contaminants.fasta"
DPR_PREFIX = "swH1N1_3frame"

# ---------------------------------------------------------------- settings
Q_RUN = 0.01            # run-level detection: precursor q-value
PEP_RUN = 0.1           # run-level detection: precursor PEP
PEP_MAX = 0.01          # best PEP of a detection
MIN_RUNS = 3            # runs with a detection
ANCHOR = 5              # residues that must match a viral sequence to count as an anchor
LOOKALIKE_PPM = 10      # mass window of the isobaric-twin check
GROUPS = ["ctr", "sw", "hu"]
TISSUES = ["UT", "LT"]
GROUP_LABEL = {"ctr": "control", "sw": "swH1N1", "hu": "huH1N1"}
NOT_IN = {"ctr": "not in mock", "sw": "not in swH1N1", "hu": "not in huH1N1"}
FOCUS = "sw"            # the DPR entries derive from swH1N1
CONTROLS = ["hu", "ctr"]
PROTEIN_NAMES = {"PAX": "PA-X"}


def group_filters(focus):
    """The two groups whose runs a peptide of the focus group must not be detected in."""
    return [g for g in ("ctr", "hu", "sw") if g != focus]


FILTERS = [  # key, short name, rule (for the swH1N1 focus)
    ("detected", "detected in a run",
     f"q-value <= {Q_RUN} and PEP <= {PEP_RUN} in at least one run, not only a value transferred "
     "into the runs"),
    ("not_1", "not in mock", "not detected in a control run (mock-inoculated pigs)"),
    ("not_2", "not in huH1N1",
     "not detected in a huH1N1 run (the DPR entries derive from the swH1N1 genome; the viral "
     "signal of the huH1N1 runs is shown under 'Viral peptides per run')"),
    ("pep", f"PEP < {PEP_MAX}", f"best PEP of a detection below {PEP_MAX}"),
    ("no_isobaric", "no isobaric twin",
     f"no canonical sequence of the same mass (within {LOOKALIKE_PPM} ppm) that shares at least "
     "half of the residues as prefix or suffix (any part of a viral protein, or an identified "
     "canonical peptide)"),
    ("no_deamid_twin", "not a deamidated canonical",
     "reading D as deamidated N and E as deamidated Q does not turn the peptide into a canonical "
     "sequence (the library holds no modified peptides, so spectra of deamidated canonical "
     "peptides are left unexplained and can be assigned to such a sequence)"),
    ("runs", f">= {MIN_RUNS} runs", f"detected in at least {MIN_RUNS} runs"),
]
CONTROL_FROM = 3        # levels from L3 on: the group filters have been applied
ORIGINS = ["junction", "frame continuation", "no viral anchor", "substitution"]
MONO = dict(G=57.02146, A=71.03711, S=87.03203, P=97.05276, V=99.06841, T=101.04768,
            C=160.03065, L=113.08406, I=113.08406, N=114.04293, D=115.02694, Q=128.05858,
            K=128.09496, E=129.04259, M=131.04049, H=137.05891, F=147.06841, R=156.10111,
            Y=163.06333, W=186.07931, U=150.95364, O=237.14773)
WATER = 18.01056

# ---------------------------------------------------------------- plot style (as Laybourn_2024)
SURFACE, INK, INK2, MUTED, GRID, AXIS = ("#fcfcfb", "#0b0b0b", "#52514e", "#898781", "#e1e0d9",
                                         "#c3c2b7")
GROUP_COLORS = {"ctr": MUTED, "sw": "#c23b3a", "hu": "#2a78d6"}
plt.rcParams.update({
    "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE,
    "savefig.dpi": 200, "savefig.bbox": "tight", "font.family": "sans-serif",
    "font.sans-serif": ["Helvetica Neue", "Helvetica", "Arial", "DejaVu Sans"],
    "font.size": 10, "text.color": INK, "axes.labelcolor": INK2, "axes.edgecolor": AXIS,
    "axes.linewidth": 0.8, "axes.spines.top": False, "axes.spines.right": False,
    "axes.titlesize": 11, "axes.titleweight": "bold", "axes.titlelocation": "left",
    "axes.titlecolor": INK, "xtick.color": AXIS, "ytick.color": AXIS, "xtick.labelcolor": INK2,
    "ytick.labelcolor": INK2, "legend.frameon": False, "legend.fontsize": 9,
})


# ---------------------------------------------------------------- helpers
def fail(msg):
    sys.exit(f"ERROR: {msg}")


def rel(path):
    """Path relative to the project folder (or the repository) for printing, never a host path."""
    p = Path(path).resolve()
    for base, prefix in ((PROJECT_DIR, ""), (REPO_DIR, "<repo>/")):
        try:
            return prefix + p.relative_to(base).as_posix()
        except ValueError:
            pass
    return p.name


def md_table(rows, header):
    def cell(c):
        return str(c).replace("|", "\\|")
    lines = ["| " + " | ".join(header) + " |", "|" + "---|" * len(header)]
    lines += ["| " + " | ".join(cell(c) for c in row) + " |" for row in rows]
    return "\n".join(lines)


def save_fig(fig, name):
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    path = FIG_DIR / f"{name}.png"
    fig.savefig(path)
    plt.close(fig)
    print(f"figure written: {rel(path)}")
    return path.relative_to(OUT_DIR).as_posix()


def save_table(df, name):
    TABLE_DIR.mkdir(parents=True, exist_ok=True)
    path = TABLE_DIR / f"{name}.tsv"
    df.to_csv(path, sep="\t", index=False)
    print(f"table written: {rel(path)}")
    return path.relative_to(OUT_DIR).as_posix()


def L(s):
    return s.replace("I", "L")


def plus(series):
    return series.fillna("").astype(str).eq("+")


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def read_fasta(path, rule):
    """{id: sequence}, {id: header}; rule 'pipe' = MaxQuant's >[^|]*\\|(.*?)\\|, 'first' = first
    word. MaxQuant keeps the first entry of a duplicated ID."""
    seqs, headers, key = {}, {}, None
    for line in open(path):
        line = line.rstrip("\n\r")
        if line.startswith(">"):
            if rule == "pipe":
                m = re.match(r">[^|]*\|(.*?)\|", line)
                key = m.group(1) if m else None
            else:
                key = line[1:].split()[0]
            if key in seqs:
                key = None
                continue
            if key:
                seqs[key], headers[key] = [], line[1:]
        elif key:
            seqs[key].append(line.strip())
    return {k: "".join(v) for k, v in seqs.items()}, headers


def mass(seq):
    return sum(MONO.get(c, 0.0) for c in seq) + WATER


def tryptic(seq, min_len=1, max_mass=float("inf")):
    """Tryptic peptides (I = L) of one sequence: Trypsin/P, up to 2 missed cleavages, with and
    without the N-terminal Met."""
    s = L(seq)
    cuts = sorted({0, len(s)} | {m.end() for m in re.finditer("[KR]", s)})
    out = set()
    for i in range(len(cuts) - 1):
        starts = [0, 1] if cuts[i] == 0 and s.startswith("M") else [cuts[i]]
        for j in range(i + 1, min(i + 4, len(cuts))):
            for a in starts:
                p = s[a:cuts[j]]
                if len(p) >= min_len and (max_mass == float("inf") or mass(p) <= max_mass):
                    out.add(p)
    return out


def occurring_in(text, peptides, k):
    """The peptides (all at least k long) that occur in text: one pass over text with a k-mer
    index of the peptides' first k residues, then a full comparison."""
    by_prefix = defaultdict(list)
    for p in peptides:
        by_prefix[p[:k]].append(p)
    found, get = set(), by_prefix.get
    for i in range(len(text) - k + 1):
        cand = get(text[i:i + k])
        if cand:
            for p in cand:
                if p not in found and text.startswith(p, i):
                    found.add(p)
    return found


def parameters(txt_dir):
    out = {}
    path = txt_dir / "parameters.txt"
    if path.exists():
        for line in open(path):
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 2:
                out.setdefault(parts[0], parts[1])
    return out


def run_label(experiment):
    t, g, p = experiment.split("_")
    return f"{t} {g} {p[1:]}"


# ---------------------------------------------------------------- inputs
def find_database(name):
    for folder in DATA_DIRS:
        if (folder / name).exists():
            return folder / name
    fail(f"{name} not found in " + ", ".join(rel(d) for d in DATA_DIRS)
         + "; run get_data_Laybourn_2024_adapted.sh")


def check_checksums(paths):
    """Compare the FASTA files read here with the checksums of the run (results/run_info.txt)."""
    if not RUN_INFO.exists():
        return ["results/run_info.txt is missing, so the FASTA files were not checked against the "
                "run."]
    recorded = {}
    for line in open(RUN_INFO):
        parts = line.split()
        if len(parts) == 2 and re.fullmatch(r"[0-9a-f]{64}", parts[0]):
            recorded[Path(parts[1]).name] = parts[0]
    notes = []
    for p in paths:
        want = recorded.get(p.name)
        if want is None:
            notes.append(f"{p.name}: not listed in results/run_info.txt")
        elif sha256(p) != want:
            fail(f"{rel(p)} differs from the file the run used (results/run_info.txt); the mapping "
                 "would not match the search")
    return notes


class Databases:
    def __init__(self, min_len, max_mass):
        self.pig_path = find_database(PIG_FASTA)
        self.notes = check_checksums([self.pig_path, VIRAL_FASTA, OWN_FASTA])
        if not CONTAMINANTS.exists():
            fail(f"{rel(CONTAMINANTS)} missing (MaxQuant_v.2.9.0/ belongs at the repository root)")
        pig = read_fasta(self.pig_path, "pipe")[0]
        con = read_fasta(CONTAMINANTS, "first")[0]
        vir, vir_headers = read_fasta(VIRAL_FASTA, "first")
        own, self.own_headers = read_fasta(OWN_FASTA, "first")
        self.dpr = {k: v for k, v in own.items() if k.startswith(DPR_PREFIX)}
        if len(self.dpr) != len(own):
            fail(f"{rel(OWN_FASTA)} holds entries other than {DPR_PREFIX}_*")
        # viral proteins: id -> (strain, protein name)
        self.viral_info = {}
        for pid, header in vir_headers.items():
            w = header.split()
            self.viral_info[pid] = (w[1], PROTEIN_NAMES.get(w[2], w[2]))
        self.viral = {pid: L(s) for pid, s in vir.items()}
        self.sw_viral = {self.viral_info[k][1]: v for k, v in self.viral.items()
                         if self.viral_info[k][0] == "swH1N1"}
        self.host_text = "|".join(L(s) for s in list(pig.values()) + list(con.values()))
        self.viral_text = "|".join(self.viral.values())
        self.canon_text = self.host_text + "|" + self.viral_text
        self.n_pig, self.n_con, self.n_vir = len(pig), len(con), len(vir)
        # search space
        self.dpr_peptides = defaultdict(set)          # peptide -> DPR entries
        for k, seq in self.dpr.items():
            for p in tryptic(seq, min_len, max_mass):
                self.dpr_peptides[p].add(k)
        self.viral_peptides = set()
        for seq in self.viral.values():
            self.viral_peptides |= tryptic(seq, min_len, max_mass)
        self.min_len = min_len

    def classify(self, peptides):
        """Host occurrence for the search space plus the given identified peptides (I = L):
        sets of DPR-specific and viral (virus-only) sequences."""
        wanted = set(self.dpr_peptides) | self.viral_peptides | {L(p) for p in peptides}
        k = min(self.min_len, min(len(p) for p in wanted))
        print(f"comparing {len(wanted):,} peptides with the pig and contaminant sequences ...")
        in_host = occurring_in(self.host_text, wanted, k)
        self.dpr_specific = {p for p in wanted if p in self.dpr_peptides and p not in in_host
                             and p not in self.viral_text}
        self.virus_only = {p for p in wanted if p in self.viral_text and p not in in_host}
        self.in_host = in_host

    def strain_of(self, p):
        p = L(p)
        strains = {self.viral_info[k][0] for k, v in self.viral.items() if p in v}
        return "both" if len(strains) == 2 else next(iter(strains), "")

    def proteins_of(self, p):
        p = L(p)
        names = defaultdict(set)
        for k, v in self.viral.items():
            if p in v:
                strain, name = self.viral_info[k]
                names[name].add(strain[:2])
        return ", ".join(f"{n} ({'/'.join(sorted(s))})" for n, s in sorted(names.items()))


# ---------------------------------------------------------------- sequence descriptions
class Describer:
    def __init__(self, db, canonical_peptides):
        self.viral = db.sw_viral
        self.canon_text = db.canon_text
        self.index = defaultdict(list)      # rounded mass -> (mass, sequence, source)
        for pid, v in db.viral.items():
            strain, name = db.viral_info[pid]
            for i in range(len(v)):
                m = WATER
                for j in range(i, min(i + 45, len(v))):
                    m += MONO.get(v[j], 0.0)
                    self.index[round(m)].append((m, v[i:j + 1], f"{strain} {name}"))
        for s in canonical_peptides:
            m = mass(s)
            self.index[round(m)].append((m, L(s), "identified peptide"))

    def _longest(self, p, side):
        for n in range(len(p), 0, -1):
            part = p[:n] if side == "start" else p[-n:]
            hits = [(name, v.find(part)) for name, v in self.viral.items() if part in v]
            if hits:
                return n, hits
        return 0, []

    @staticmethod
    def _where(hits, n):
        return "/".join(f"{name} {start + 1}-{start + n}" for name, start in hits[:3])

    def origin(self, p):
        p = L(p)
        n1, h1 = self._longest(p, "start")
        n2, h2 = self._longest(p, "end")
        if n1 >= ANCHOR and n2 >= ANCHOR and n1 + n2 >= len(p) and n1 < len(p):
            return "junction", f"{self._where(h1, n1)} | {self._where(h2, n2)}"
        for name, v in self.viral.items():
            for i in range(len(v) - len(p) + 1):
                diff = []
                for j in range(len(p)):
                    if v[i + j] != p[j]:
                        diff.append(j)
                        if len(diff) > 1:
                            break
                if len(diff) == 1:
                    j = diff[0]
                    return "substitution", f"{name} {v[i + j]}{i + j + 1}{p[j]}"
        if max(n1, n2) >= ANCHOR:
            if n1 >= n2:
                return "frame continuation", f"{self._where(h1, n1)} + {len(p) - n1} new"
            return "frame continuation", f"{len(p) - n2} new + {self._where(h2, n2)}"
        n, h = (n1, h1) if n1 >= n2 else (n2, h2)
        where = f" ({self._where(h, n)})" if n >= 3 else ""
        return "no viral anchor", f"longest viral match {n} of {len(p)} residues{where}"

    def isobaric_twin(self, p):
        p = L(p)
        m = mass(p)
        best = None
        for key in (round(m) - 1, round(m), round(m) + 1):
            for mm, s, src in self.index.get(key, []):
                if s == p or abs(mm - m) / m * 1e6 > LOOKALIKE_PPM:
                    continue
                k = min(len(s), len(p))
                pre = next((i for i in range(k) if s[i] != p[i]), k)
                suf = next((i for i in range(k) if s[-1 - i] != p[-1 - i]), k)
                share = max(pre, suf) / len(p)
                if share >= 0.5 and (best is None or share > best[0]):
                    best = (share, f"{s} ({src}, {(m - mm) / m * 1e6:+.1f} ppm)")
        return best[1] if best else ""

    def deamidated_twin(self, p):
        """A canonical sequence that the peptide equals when D is read as N and E as Q."""
        s = L(p)
        if not re.search("[DE]", s):
            return ""
        pattern = "".join("[DN]" if c == "D" else "[EQ]" if c == "E" else c for c in s)
        m = re.search(pattern, self.canon_text)
        return m.group(0) if m else ""


# ---------------------------------------------------------------- evidence
EV_COLS = ["Experiment", "Sequence", "Charge", "Q-value", "PEP", "Score", "Precursor found",
           "Number of fragments", "Tag length", "Intensity", "Retention time", "Peptide ID", "id"]


def evidence_for(txt_dir, peptide_ids, cache_name):
    """evidence.txt rows of the given peptides, with a 'detected' column; cached in tables/."""
    path = txt_dir / "evidence.txt"
    if not path.exists():
        fail(f"{rel(path)} missing")
    st = path.stat()
    ids = sorted(int(i) for i in peptide_ids)
    key = hashlib.sha1(f"{st.st_size}:{st.st_mtime_ns}:{ids}".encode()).hexdigest()
    cache = TABLE_DIR / f"{cache_name}.tsv"
    ev = None
    if cache.exists():
        with open(cache) as fh:
            if fh.readline().strip() == f"# cache key {key}":
                print(f"evidence rows from the cache {rel(cache)}")
                ev = pd.read_csv(cache, sep="\t", skiprows=1, low_memory=False)
    if ev is None:
        print(f"reading {rel(path)} ({st.st_size / 1e9:.1f} GB) ...")
        wanted = set(ids)
        parts = [chunk[chunk["Peptide ID"].isin(wanted)]
                 for chunk in pd.read_csv(path, sep="\t", usecols=lambda c: c in EV_COLS,
                                          chunksize=500_000, low_memory=False)]
        ev = pd.concat(parts, ignore_index=True)
        TABLE_DIR.mkdir(parents=True, exist_ok=True)
        with open(cache, "w") as fh:
            fh.write(f"# cache key {key}\n")
            ev.to_csv(fh, sep="\t", index=False)
        print(f"evidence rows cached: {rel(cache)}")
    ev["group"] = ev["Experiment"].str.split("_").str[1]
    ev["tissue"] = ev["Experiment"].str.split("_").str[0]
    ev["detected"] = (ev["Q-value"] <= Q_RUN) & (ev["PEP"] <= PEP_RUN)
    return ev


def peptide_table(cands, ev, describer, db):
    """One row per candidate peptide: detections, descriptions and the filter inputs."""
    by_peptide = {k: g for k, g in ev.groupby("Peptide ID")}
    empty = ev.iloc[0:0]
    rows = []
    for _, r in cands.iterrows():
        e = by_peptide.get(r["id"], empty)
        det = e[e["detected"]]
        runs = sorted(set(det["Experiment"]))
        origin, detail = describer.origin(r["Sequence"])
        entries = sorted(db.dpr_peptides.get(L(r["Sequence"]), set()))
        row = {
            "id": r["id"], "Sequence": r["Sequence"], "origin": origin, "origin detail": detail,
            "n DPR entries": len(entries), "DPR entries": ";".join(entries),
            "peptides.txt PEP": r["PEP"],
            "best q-value": e["Q-value"].min() if len(e) else np.nan,
            "best PEP": det["PEP"].min() if len(det) else np.nan,
            "best run": e.sort_values(["Q-value", "PEP"])["Experiment"].iloc[0] if len(e) else "",
            "runs detected": len(runs), "detected in": ", ".join(runs),
            "detections with MS1 precursor": int(plus(det["Precursor found"]).sum()),
            "runs with a value": int(e["Experiment"].nunique()),
            "isobaric twin": describer.isobaric_twin(r["Sequence"]),
            "deamidated twin": describer.deamidated_twin(r["Sequence"]),
        }
        for g in GROUPS:
            row[f"runs {g}"] = sum(x.split("_")[1] == g for x in runs)
        rows.append(row)
    cols = ["id", "Sequence", "origin", "origin detail", "n DPR entries", "DPR entries",
            "peptides.txt PEP", "best q-value", "best PEP", "best run", "runs detected",
            "detected in", "detections with MS1 precursor", "runs with a value", "isobaric twin",
            "deamidated twin"] + [f"runs {g}" for g in GROUPS]
    return pd.DataFrame(rows, columns=cols)


def filter_values(df, focus):
    """Filter results (booleans) of each peptide for the given focus group."""
    a, b = group_filters(focus)
    return pd.DataFrame({
        "detected": df["runs detected"] > 0,
        "not_1": df[f"runs {a}"] == 0,
        "not_2": df[f"runs {b}"] == 0,
        "pep": df["best PEP"] < PEP_MAX,
        "no_isobaric": df["isobaric twin"].eq(""),
        "no_deamid_twin": df["deamidated twin"].eq(""),
        "runs": df["runs detected"] >= MIN_RUNS,
    }, index=df.index)


def cascade_levels(values):
    """Level reached (number of filters passed in order) and the first filter failed."""
    keys = [k for k, _, _ in FILTERS]
    level = pd.Series(0, index=values.index)
    lost = pd.Series("", index=values.index)
    alive = pd.Series(True, index=values.index)
    for i, (key, short, _) in enumerate(FILTERS, 1):
        fails = alive & ~values[key]
        lost[fails] = short
        alive &= values[key]
        level[alive] = i
    return level, lost, values[keys]


# ---------------------------------------------------------------- viral groups
def viral_groups(txt_dir, db, ev):
    """Per viral protein: the protein group that contains it, its size, DPR entries, peptides and
    runs with a detection per group of samples."""
    path = txt_dir / "proteinGroups.txt"
    pg = pd.read_csv(path, sep="\t", low_memory=False,
                     usecols=lambda c: c in {"Protein IDs", "Peptides", "Number of proteins",
                                             "Decoy", "Peptide IDs", "id"})
    if "Decoy" in pg.columns:
        pg = pg[~plus(pg["Decoy"])]
    ids = pg["Protein IDs"].str.split(";")
    det = ev[ev["detected"]] if ev is not None else None
    out = {}
    for pid in db.viral_info:
        hit = pg[ids.map(lambda x: pid in x)]
        if hit.empty:
            out[pid] = None
            continue
        g = hit.iloc[0]
        members = g["Protein IDs"].split(";")
        runs = {}
        if det is not None:
            pids = {int(x) for x in str(g["Peptide IDs"]).split(";") if x}
            d = det[det["Peptide ID"].isin(pids)]
            runs = {grp: d.loc[d["group"] == grp, "Experiment"].nunique() for grp in GROUPS}
        names = sorted({db.viral_info[m][1] for m in members if m in db.viral_info})
        out[pid] = {"proteins": int(g["Number of proteins"]), "names": names,
                    "dpr": sum(m.startswith(DPR_PREFIX) for m in members),
                    "peptides": int(g["Peptides"]), "runs": runs,
                    "peptide_ids": str(g["Peptide IDs"])}
    return out


def group_peptide_ids(txt_dir, db):
    pg = pd.read_csv(txt_dir / "proteinGroups.txt", sep="\t", low_memory=False,
                     usecols=["Protein IDs", "Peptide IDs"])
    keep = pg["Protein IDs"].str.split(";").map(lambda x: any(i in db.viral_info for i in x))
    return {int(x) for s in pg.loc[keep, "Peptide IDs"] for x in str(s).split(";") if x}


def runs_per_group(ev, peptide_id):
    d = ev[ev["detected"] & (ev["Peptide ID"] == peptide_id)]
    return " / ".join(str(d.loc[d["group"] == g, "Experiment"].nunique()) for g in GROUPS)


# ---------------------------------------------------------------- figure
def figure_runs(per_run, design):
    runs = list(design["Experiment"])
    x = np.arange(len(runs))
    vals = per_run.reindex(runs)
    fig, ax = plt.subplots(figsize=(10, 3.6))
    ax.bar(x, vals["viral peptides"], width=0.7,
           color=[GROUP_COLORS[r.split("_")[1]] for r in runs])
    top = max(vals["viral peptides"].max(), 1)
    dpr_runs = vals[vals["DPR-specific peptides"] > 0]
    for r, row in dpr_runs.iterrows():
        i = runs.index(r)
        ax.plot(i, row["viral peptides"] + top * 0.06, marker="D", markersize=6, color=INK,
                markeredgecolor=SURFACE, markeredgewidth=1.5, linestyle="none")
        if row["DPR-specific peptides"] > 1:
            ax.text(i, row["viral peptides"] + top * 0.12, int(row["DPR-specific peptides"]),
                    ha="center", fontsize=7, color=INK2)
    for i in range(1, len(runs)):
        if runs[i].split("_")[:2] != runs[i - 1].split("_")[:2]:
            ax.axvline(i - 0.5, color=GRID, linewidth=0.8)
    ax.set_xticks(x, [run_label(r) for r in runs], rotation=90, fontsize=6.5)
    ax.tick_params(axis="x", length=0)
    ax.set_xlim(-0.6, len(runs) - 0.4)
    ax.set_ylim(0, top * 1.2)
    ax.set_ylabel("viral peptides detected")
    ax.grid(axis="y", color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)
    ax.set_title("Viral and DPR-specific peptides detected per run", pad=24)
    handles = [Patch(color=GROUP_COLORS[g], label=GROUP_LABEL[g]) for g in GROUPS]
    handles.append(Line2D([], [], marker="D", color=INK, markeredgecolor=SURFACE,
                          linestyle="none", label="DPR-specific peptide detected"))
    ax.legend(handles=handles, ncol=4, loc="lower left", bbox_to_anchor=(0, 1.0), fontsize=8.5,
              handlelength=1.2, columnspacing=1.2)
    return save_fig(fig, "dpr_viral_peptides_per_run")


# ---------------------------------------------------------------- main
def main():
    start = time.time()
    design = pd.read_csv(DESIGN, sep="\t", dtype=str)
    design["tissue"] = design["Experiment"].str.split("_").str[0]
    design["group"] = design["Experiment"].str.split("_").str[1]
    design["pig"] = design["Experiment"].str.rsplit("_p", n=1).str[1].astype(int)
    design["order"] = [TISSUES.index(t) * 1000 + GROUPS.index(g) * 100 + p
                       for t, g, p in zip(design.tissue, design.group, design.pig)]
    design = design.sort_values("order").reset_index(drop=True)
    n_runs = design.groupby("group").size().to_dict()

    params = parameters(TXT_DIR)
    min_len = int(params.get("Min. peptide Length", 7))
    max_mass = float(params.get("Max. peptide mass [Da]", 4600))
    print("reading the FASTA files ...")
    db = Databases(min_len, max_mass)

    pep = pd.read_csv(TXT_DIR / "peptides.txt", sep="\t", low_memory=False,
                      usecols=lambda c: c in {"id", "Sequence", "Decoy", "PEP",
                                              "Potential contaminant"})
    n_decoy_peptides = int(plus(pep["Decoy"]).sum()) if "Decoy" in pep.columns else 0
    pep = pep[~plus(pep["Decoy"])] if "Decoy" in pep.columns else pep
    db.classify(pep["Sequence"])
    print(f"DPR entries: {len(db.dpr):,}; canonical sequences: "
          f"{db.n_pig + db.n_con + db.n_vir:,}")

    # modifications and decoys in the output (the two DIA differences)
    msp = pd.read_csv(TXT_DIR / "modificationSpecificPeptides.txt", sep="\t", low_memory=False,
                      usecols=["Modifications"])
    n_modified = int((msp["Modifications"] != "Unmodified").sum())
    pg_decoys = pd.read_csv(TXT_DIR / "proteinGroups.txt", sep="\t", low_memory=False,
                            usecols=["Decoy"])
    n_decoy_groups = int(plus(pg_decoys["Decoy"]).sum())

    # DPR-specific identified peptides
    keyed = pep["Sequence"].map(L)
    in_dpr = pep[keyed.isin(set(db.dpr_peptides))]
    cands = in_dpr[in_dpr["Sequence"].map(L).isin(db.dpr_specific)].copy()
    shared = in_dpr[~in_dpr["Sequence"].map(L).isin(db.dpr_specific)]
    shared_viral = int(shared["Sequence"].map(L).isin(db.virus_only).sum())
    viral_pep = pep[keyed.isin(db.virus_only)].copy()
    viral_pep["strain"] = viral_pep["Sequence"].map(db.strain_of)
    print(f"DPR-specific peptides: {len(cands)} ({len(shared)} more peptides of DPR entries also "
          f"occur in canonical sequences); viral peptides: {len(viral_pep)}")

    # evidence: candidates, viral peptides and the peptides of viral protein groups
    group_ids = group_peptide_ids(TXT_DIR, db)
    ev = evidence_for(TXT_DIR, set(cands["id"]) | set(viral_pep["id"]) | group_ids,
                      "dpr_evidence")

    canonical_peptides = [s for s in pep["Sequence"] if L(s) not in db.dpr_specific]
    describer = Describer(db, canonical_peptides)
    T = peptide_table(cands, ev, describer, db)
    values = {f: filter_values(T, f) for f in [FOCUS] + CONTROLS}
    T["level"], T["lost at"], fv = cascade_levels(values[FOCUS])
    T = pd.concat([T, fv], axis=1)
    control_level = {f: cascade_levels(values[f])[0] for f in CONTROLS}
    n_final = len(FILTERS)

    # cascade table
    rows = []
    for i in range(n_final + 1):
        row = {"level": f"L{i}", "filter": "MaxDIA 1% FDR" if i == 0 else FILTERS[i - 1][1],
               "peptides": int((T["level"] >= i).sum()),
               "lost": 0 if i == 0 else int((T["level"] == i - 1).sum())}
        for f in CONTROLS:
            row[f"{GROUP_LABEL[f]}-only control"] = (int((control_level[f] >= i).sum())
                                                     if i >= CONTROL_FROM else "")
        kept = T[T["level"] >= i]
        row["DPR entries"] = len({e for s in kept["DPR entries"] for e in s.split(";") if e})
        for o in ORIGINS:
            row[o] = int((kept["origin"] == o).sum())
        rows.append(row)
    levels = pd.DataFrame(rows)

    # search space and detection rates
    det_ev = ev[ev["detected"]]
    det_by_pid = det_ev.groupby("Peptide ID")["group"].agg(set).to_dict()
    space = []

    def space_row(label, n_space, ids):
        sw = sum("sw" in det_by_pid.get(i, set()) for i in ids)
        space.append({"class": label, "tryptic peptides in the search space": n_space,
                      "identified (1% FDR)": len(ids),
                      "share identified": f"{len(ids) / n_space:.2%}" if n_space else "-",
                      "detected in a swH1N1 run": sw})
    dpr_space = [p for p in db.dpr_peptides if p in db.dpr_specific]
    space_row("DPR-specific", len(dpr_space), list(cands["id"]))
    for strain, label in (("swH1N1", "viral, swH1N1 only"), ("both", "viral, both strains"),
                          ("huH1N1", "viral, huH1N1 only")):
        n = sum(db.strain_of(p) == strain for p in db.viral_peptides if p in db.virus_only)
        space_row(label, n, list(viral_pep.loc[viral_pep["strain"] == strain, "id"]))
    space = pd.DataFrame(space)
    dpr_entries_space = len({e for p in dpr_space for e in db.dpr_peptides[p]})

    # viral and DPR-specific peptides per run
    vir_det = det_ev[det_ev["Peptide ID"].isin(set(viral_pep["id"]))]
    vir_det = vir_det.merge(viral_pep[["id", "strain"]], left_on="Peptide ID", right_on="id",
                            suffixes=("", "_pep"))
    dpr_det = det_ev[det_ev["Peptide ID"].isin(set(cands["id"]))]
    per_run = pd.DataFrame(index=list(design["Experiment"]))
    per_run["group"] = per_run.index.str.split("_").str[1]
    per_run["tissue"] = per_run.index.str.split("_").str[0]
    per_run["viral peptides"] = vir_det.groupby("Experiment")["Peptide ID"].nunique()
    for strain in ("swH1N1", "both", "huH1N1"):
        x = vir_det[vir_det["strain"] == strain]
        per_run[f"viral {strain}"] = x.groupby("Experiment")["Peptide ID"].nunique()
    per_run["DPR-specific peptides"] = dpr_det.groupby("Experiment")["Peptide ID"].nunique()
    per_run = per_run.fillna(0)
    for c in per_run.columns[2:]:
        per_run[c] = per_run[c].astype(int)
    fig_runs = figure_runs(per_run, design)

    def run_summary(col):
        out = []
        for t in TISSUES:
            for g in GROUPS:
                v = per_run.loc[(per_run.tissue == t) & (per_run.group == g), col]
                out.append((t, g, f"{v.median():g} ({v.min()}-{v.max()})", int((v >= 2).sum()),
                            len(v)))
        return out

    # side effects on the canonical viral proteins
    ours = viral_groups(TXT_DIR, db, ev)
    base, base_ev, base_viral = None, None, None
    if BASELINE_TXT != TXT_DIR and (BASELINE_TXT / "proteinGroups.txt").exists():
        bpep = pd.read_csv(BASELINE_TXT / "peptides.txt", sep="\t", low_memory=False,
                           usecols=lambda c: c in {"id", "Sequence", "Decoy"})
        if "Decoy" in bpep.columns:
            bpep = bpep[~plus(bpep["Decoy"])]
        base_viral = bpep[bpep["Sequence"].map(L).isin(db.virus_only)]
        base_ev = evidence_for(BASELINE_TXT, group_peptide_ids(BASELINE_TXT, db)
                               | set(base_viral["id"]), "baseline_viral_evidence")
        base = viral_groups(BASELINE_TXT, db, base_ev)

    # tables
    out_cols = (["Sequence", "origin", "origin detail", "level", "lost at", "best q-value",
                 "best PEP", "best run", "runs detected", "detected in", "runs ctr", "runs sw",
                 "runs hu", "detections with MS1 precursor", "runs with a value",
                 "isobaric twin", "deamidated twin", "n DPR entries", "DPR entries",
                 "peptides.txt PEP"] + [k for k, _, _ in FILTERS])
    T = T.sort_values(["level", "runs detected", "best q-value"],
                      ascending=[False, False, True])
    t_peptides = save_table(T[out_cols], "dpr_peptides")
    cand_ev = ev[ev["Peptide ID"].isin(set(cands["id"]))].sort_values(["Sequence", "Q-value"])
    save_table(cand_ev.drop(columns=["id"]), "dpr_detections")
    save_table(levels, "dpr_levels")
    save_table(space, "dpr_search_space")
    save_table(per_run.rename_axis("run").reset_index(), "dpr_runs")

    # ------------------------------------------------------------ answers.md
    n0 = len(T)
    final = T[T["level"] == n_final]
    nk = len(final)
    ctrl_final = {f: int((control_level[f] == n_final).sum()) for f in CONTROLS}
    version = params.get("Version", "?")
    lvl = levels.set_index("level")

    def fmt(x, spec):
        return format(x, spec) if pd.notna(x) else "-"

    def peptide_fate(r):
        groups = ", ".join(f"{GROUP_LABEL[g]} {r[f'runs {g}']}/{n_runs.get(g, 0)}"
                           for g in GROUPS if r[f"runs {g}"])
        text = (f"`{r['Sequence']}` ({len(r['Sequence'])} residues, {r['origin']}) is detected "
                f"in {r['runs detected']} run{'s' if r['runs detected'] != 1 else ''}"
                + (f" ({groups})" if groups else "")
                + f"; its best match is in {r['best run'] or '-'} (q-value "
                f"{fmt(r['best q-value'], '.4f')}, PEP {fmt(r['best PEP'], '.3f')})")
        if r["level"] < n_final:
            text += f"; lost at '{r['lost at']}'"
        return text + "."

    sw_runs = per_run[per_run.group == "sw"]["viral peptides"]
    hu_runs = per_run[per_run.group == "hu"]["viral peptides"]
    ctr_runs = per_run[per_run.group == "ctr"]["viral peptides"]
    sp = space.set_index("class")
    sw_rows = sp.loc[["viral, swH1N1 only", "viral, both strains"]]
    sw_n_space = int(sw_rows["tryptic peptides in the search space"].sum())
    sw_n_ident = int(sw_rows["identified (1% FDR)"].sum())
    sw_n_det = int(sw_rows["detected in a swH1N1 run"].sum())
    n_hu_specific = int(sp.loc["viral, huH1N1 only", "identified (1% FDR)"])

    summary = [
        f"- **{n0} peptide{'s' if n0 != 1 else ''}** at MaxDIA's 1% FDR "
        f"{'occur' if n0 != 1 else 'occurs'} only in DPR entries and in no canonical sequence; "
        f"{len(shared)} more peptides of DPR entries also occur in canonical sequences "
        f"({shared_viral} of them in the viral proteins).",
    ]
    if n0 and n0 <= 5:
        summary += [f"- {peptide_fate(r)}" for _, r in T.iterrows()]
    summary += [
        f"- **{nk} peptide{'s' if nk != 1 else ''} pass{'es' if nk == 1 else ''} all "
        f"{n_final} filters.** Negative controls through the same filters: "
        + ", ".join(f"{ctrl_final[f]} {GROUP_LABEL[f]}-only" for f in CONTROLS)
        + f" ({n_runs.get('hu', 0)} huH1N1 and {n_runs.get('ctr', 0)} control runs against "
        f"{n_runs.get('sw', 0)} swH1N1 runs).",
        f"- The search space holds {len(dpr_space):,} DPR-specific tryptic peptides from "
        f"{dpr_entries_space:,} of the {len(db.dpr):,} DPR entries; {n0} "
        f"{'was' if n0 == 1 else 'were'} identified. Of {sw_n_space:,} tryptic peptides of the "
        f"swH1N1 proteins (strain-specific or shared with huH1N1), {sw_n_ident} were identified "
        f"and {sw_n_det} detected in a swH1N1 run.",
        f"- Viral protein is scarce in this tissue: swH1N1 runs show a median of "
        f"{sw_runs.median():g} viral peptides (range {sw_runs.min()}-{sw_runs.max()}), huH1N1 "
        f"runs {hu_runs.median():g} ({hu_runs.min()}-{hu_runs.max()}), control runs "
        f"{ctr_runs.median():g} ({ctr_runs.min()}-{ctr_runs.max()}); "
        + (f"{n_hu_specific} huH1N1-specific peptides are identified. " if n_hu_specific
           else "no huH1N1-specific peptide is identified. ") +
        "A DPR-specific peptide "
        "comes from a single deletion variant and spans its junction or new reading frame, so "
        "it is expected far below the level of the canonical viral protein.",
    ]
    if nk == 0:
        summary.append(
            "- **This search gives no evidence for DPRs in the Laybourn data.** It cannot exclude "
            "them either: with so little viral protein detected, DPR peptides would lie below "
            "the detection limit of this measurement.")

    parts = [
        "# Laybourn_2024_adapted: evidence for DPR sequences",
        "",
        "Generated by `analysis_of_results/scripts/dpr_evidence.py`; do not edit by hand. "
        "Definitions are in the script's docstring; per-peptide tables go to `tables/` and figures "
        "to `figures/` (both not in git).",
        "",
        f"Search: MaxQuant {version} (MaxDIA), the 44 DIA runs of Laybourn et al. (2024; PRIDE "
        f"PXD052229: upper and lower trachea of 6 mock-, 8 swH1N1- and 8 huH1N1-inoculated pigs), "
        f"library predicted from the FASTA files: pig UniProt ({db.n_pig:,} entries), "
        f"{db.n_vir} swH1N1 and huH1N1 proteins and `parameter/additional_proteins.fasta` with "
        f"{len(db.dpr):,} DPR entries (`{DPR_PREFIX}_uniq_*`). Otherwise identical to "
        "Laybourn_2024.",
        "",
        "## Summary",
        "",
        *summary,
        "",
        "## How this DIA analysis differs from Bergant_2023_adapted",
        "",
        "- **No MS/MS spectra, no match between runs.** Every MaxDIA identification is a match of "
        "library fragment ions in a wide isolation window. MaxDIA reports each precursor that "
        "passes the experiment-wide 1% FDR in every run where its q-value is below 0.9, so a "
        f"row in evidence.txt is not an identification in that run. A peptide counts as "
        f"detected in a run if it has q-value <= {Q_RUN} and PEP <= {PEP_RUN} there (the rule "
        "of the Laybourn_2024 analysis); this replaces Bergant's filters 'MS/MS' and 'main "
        "search'.",
        f"- **No decoys in the output.** MaxDIA computes its q-values with decoys but writes none "
        f"to the tables (decoy peptides: {n_decoy_peptides}, decoy protein groups: "
        f"{n_decoy_groups}), so decoys cannot be followed through the filters. Negative-control "
        "runs take their place: peptides detected only in huH1N1 runs (as many runs as swH1N1, "
        "infected tissue) or only in control runs go through the same filters with the groups "
        "swapped. Unlike decoys, these controls also catch false matches of host spectra; they "
        "do not catch false matches that depend on swH1N1 protein (see Limitations).",
        f"- **No modified peptides.** The library predicted from the FASTA files holds no "
        f"modified peptides: {n_modified} of {len(msp):,} modification-specific peptides carry a "
        "modification, although oxidation (M), acetylation (protein N-term) and deamidation (N) "
        "were set as variable modifications. Bergant's two deamidation filters therefore have "
        "nothing to act on. The risk behind them grows instead: spectra of deamidated canonical "
        "peptides stay unexplained and can be assigned to a DPR sequence with D or E at that "
        "position. Filter 'not a deamidated canonical' checks the sequences for this.",
        "",
        "## Filters and what each one removes",
        "",
        "Filters are applied in this order; each level keeps the peptides that pass all filters "
        "so far. The controls go through the same filters from the group filters on, with "
        "'not in mock' and 'not in huH1N1' replaced by 'not in' the other two groups.",
        "",
        md_table([(f"{i}", short, rule) for i, (_, short, rule) in enumerate(FILTERS, 1)],
                 ["#", "Filter", "Rule"]),
        "",
        md_table([(r["level"], r["filter"], r["peptides"], r["lost"],
                   *[r[f"{GROUP_LABEL[f]}-only control"] if r[f"{GROUP_LABEL[f]}-only control"]
                     != "" else "-" for f in CONTROLS],
                   r["DPR entries"], *[r[o] for o in ORIGINS]) for _, r in levels.iterrows()],
                 ["Level", "After", "Peptides", "Lost",
                  *[f"{GROUP_LABEL[f]}-only control" for f in CONTROLS],
                  "DPR entries with one of them", *ORIGINS]),
        "",
        f"## DPR-specific peptides ({n0})",
        "",
    ]
    if n0:
        parts += [
            md_table([(f"`{r['Sequence']}`", r["origin"], r["origin detail"],
                       r["n DPR entries"], fmt(r["best q-value"], ".4f"),
                       fmt(r["best PEP"], ".3f"),
                       " / ".join(str(r[f"runs {g}"]) for g in GROUPS),
                       r["detected in"] or "-", f"L{r['level']}",
                       r["lost at"] or "passes all")
                      for _, r in T.head(50).iterrows()],
                     ["Peptide", "Origin", "Where", "DPR entries", "Best q-value", "Best PEP",
                      "Runs detected (ctr / sw / hu)", "Detected in", "Level", "Lost at"]),
            "",
            f"All of them, with the isobaric and deamidated twins, are in `{t_peptides}`.",
            "",
        ]
        if n0 <= 10:
            near = cand_ev[cand_ev["Q-value"] <= 0.05].sort_values(["Sequence", "Q-value"])
            parts += [
                "Every run with q-value <= 0.05 (detected: also PEP <= 0.1); 'MS1 precursor' is "
                "MaxDIA's flag 'Precursor found':",
                "",
                md_table([(f"`{r['Sequence']}`", r["Experiment"], r["Charge"],
                           f"{r['Q-value']:.4f}", f"{r['PEP']:.3f}",
                           "yes" if r["detected"] else "no",
                           "yes" if str(r["Precursor found"]) == "+" else "no",
                           r["Number of fragments"]) for _, r in near.iterrows()],
                         ["Peptide", "Run", "Charge", "q-value", "PEP", "Detected",
                          "MS1 precursor", "Fragments matched"]) if len(near) else "None.",
                "",
            ]
    else:
        parts += ["None.", ""]

    parts += [
        "## Search space and detection rate",
        "",
        "Tryptic peptides of the database that the library could hold (at least "
        f"{min_len} residues, at most {max_mass:g} Da), how many of them MaxDIA identified, and "
        "how many of those are detected in at least one swH1N1 run. Viral peptides occur in no "
        "pig or contaminant sequence.",
        "",
        md_table([(r["class"], f"{r['tryptic peptides in the search space']:,}",
                   r["identified (1% FDR)"], r["share identified"],
                   r["detected in a swH1N1 run"]) for _, r in space.iterrows()],
                 ["Peptides", "In the search space", "Identified", "Share", "Detected in a "
                  "swH1N1 run"]),
        "",
        "## Viral peptides per run",
        "",
        f"Viral peptides detected per run (q-value <= {Q_RUN}, PEP <= {PEP_RUN}): median "
        "(range), and the runs with at least two. Control and huH1N1 runs can show single viral "
        "peptides; see the side effects below for which peptides these are.",
        "",
        md_table([(t, GROUP_LABEL[g], m, f"{k}/{n}") for t, g, m, k, n in
                  run_summary("viral peptides")],
                 ["Tissue", "Group", "Viral peptides per run", "Runs with >= 2"]),
        "",
        f"![Viral and DPR-specific peptides per run]({fig_runs})",
        "",
        "## Side effect: canonical viral proteins",
        "",
        "DPR entries contain long stretches of the canonical viral proteins, so MaxQuant's protein "
        "inference puts them into the groups of those proteins and can change which canonical "
        "peptides and proteins are reported. Per viral protein, the protein group that contains "
        "it (peptides of the whole group, DPR-specific ones included; runs with a detection of "
        "one of its peptides, ctr / sw / hu):",
        "",
    ]
    if base is not None:
        def cell(g, name, with_dpr):
            if g is None:
                return "in no protein group"
            others = [n for n in g["names"] if n != name]
            dpr = f", {g['dpr']} DPR entries" if with_dpr else ""
            runs = " / ".join(str(g["runs"].get(x, 0)) for x in GROUPS)
            return (f"group of {g['proteins']}{dpr}"
                    + (f" (with {', '.join(others)})" if others else "")
                    + f": {g['peptides']} peptides; runs {runs}")

        def group_of_name(groups, name):
            # the swH1N1 protein first; its huH1N1 counterpart is in the same group when shared
            for pid, (strain, n) in sorted(db.viral_info.items(),
                                           key=lambda kv: kv[1][0] != "swH1N1"):
                if n == name and groups[pid] is not None:
                    return groups[pid]
            return None
        rows, absent = [], []
        for name in sorted({n for _, n in db.viral_info.values()}):
            b, o = group_of_name(base, name), group_of_name(ours, name)
            if b is None and o is None:
                absent.append(name)
                continue
            rows.append((name, cell(b, name, False), cell(o, name, True)))
        seq_id = dict(zip(viral_pep["Sequence"], viral_pep["id"]))
        base_seq_id = dict(zip(base_viral["Sequence"], base_viral["id"]))
        gained = sorted(set(seq_id) - set(base_seq_id))
        lost = sorted(set(base_seq_id) - set(seq_id))
        gained_runs = {s: runs_per_group(ev, seq_id[s]) for s in gained}
        lost_runs = {s: runs_per_group(base_ev, base_seq_id[s]) for s in lost}
        id_seq = dict(zip(viral_pep["id"], viral_pep["Sequence"]))
        off = vir_det[vir_det["group"] != "sw"].drop_duplicates(["Experiment", "Peptide ID"])
        n_off = len(off)
        n_off_gained = int(off["Peptide ID"].map(id_seq).isin(set(gained)).sum())
        bdet = base_ev[base_ev["detected"] & base_ev["Peptide ID"].isin(set(base_viral["id"]))]
        n_off_base = len(bdet[bdet["group"] != "sw"].drop_duplicates(["Experiment", "Peptide ID"]))
        gained_off = [s for s in gained
                      if any(int(x) for i, x in enumerate(gained_runs[s].split(" / "))
                             if GROUPS[i] != "sw")]
        parts += [
            md_table(rows, ["Protein", "Laybourn_2024 (no additional file)",
                            "This search (with DPR entries)"]),
            "",
            f"Proteins of both strains with the same name share one group in both searches. In no "
            f"protein group in either search: {', '.join(absent) or 'none'}.",
            "",
            f"Viral peptides identified here but not in Laybourn_2024 ({len(gained)}; runs with a "
            "detection, ctr / sw / hu): "
            + ("; ".join(f"`{s}` ({db.proteins_of(s)}; {gained_runs[s]})" for s in gained)
               or "none") + ". "
            f"Identified only in Laybourn_2024 ({len(lost)}): "
            + ("; ".join(f"`{s}` ({db.proteins_of(s)}; {lost_runs[s]})" for s in lost)
               or "none") + ".",
            "",
            f"{len(gained_off)} of the {len(gained)} gained peptides are detected in control or "
            "huH1N1 runs, where no swH1N1 protein is expected"
            + (" (no huH1N1-specific peptide is identified at all)" if n_hu_specific == 0
               else "")
            + ". Peptides found as often in those runs as in swH1N1 runs are more likely false "
            f"matches than viral protein. In control and huH1N1 runs, viral peptides are detected "
            f"{n_off} times here (peptide x run), {n_off_gained} of them by gained peptides; in "
            f"Laybourn_2024, {n_off_base} times.",
            "",
            "Both searches use the same 44 runs and the same settings, so these differences come "
            "from the additional FASTA file: it changes the library, MaxDIA's score distributions "
            "and the protein inference. Viral protein results from this search are therefore not "
            "comparable with Laybourn_2024; use it for the DPR question only.",
            "",
        ]
    else:
        parts += ["Laybourn_2024 results not found; comparison skipped.", ""]

    parts += [
        "## Limitations",
        "",
        "- The negative-control runs estimate false matches that do not depend on the virus "
        "(host spectra, noise). False matches that need swH1N1 protein, such as spectra of "
        "modified, semi-tryptic or variant viral peptides assigned to a similar DPR sequence, "
        "occur in swH1N1 runs only and are not estimated; the filters 'no isobaric twin' and "
        "'not a deamidated canonical' target part of them.",
        "- MaxDIA's q-values are computed for all precursors together. For a small class such as "
        "DPR-specific peptides, the share of false matches can be several times higher (as in "
        "Bergant_2023_adapted, where decoys could be counted).",
        "- The library holds no modified peptides (see above), so modified viral and host "
        "peptides are invisible to this search and their spectra are free to match other "
        "sequences.",
        "- Fragment spectra have not been inspected. MaxDIA's fragment matches are in msms.txt "
        "(Matches column, linked through MS/MS IDs) if a peptide needs a closer look.",
        "- A negative result does not show that DPRs are absent: viral protein itself is close to "
        "the detection limit of this measurement.",
        "",
        "## Inputs and software",
        "",
        f"Canonical FASTA files: {rel(db.pig_path)}, parameter/viral_proteins.fasta, "
        f"{rel(CONTAMINANTS)}; checked against results/run_info.txt"
        + ("" if not db.notes else " (" + "; ".join(db.notes) + ")") + ". "
        + (f"Comparison search: {rel(BASELINE_TXT)}." if base is not None else ""),
        "",
        f"Python {platform.python_version()}, pandas {pd.__version__}, numpy {np.__version__}, "
        f"matplotlib {matplotlib.__version__}; runtime {time.time() - start:.0f} s.",
        "",
    ]
    out = OUT_DIR / "answers.md"
    out.write_text("\n".join(parts))
    print(f"answers written: {rel(out)}")
    print(levels[["level", "filter", "peptides", "lost"]
                 + [f"{GROUP_LABEL[f]}-only control" for f in CONTROLS]].to_string(index=False))


if __name__ == "__main__":
    main()
