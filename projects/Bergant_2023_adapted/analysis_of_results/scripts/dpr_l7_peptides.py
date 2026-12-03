r"""The DPR-specific peptides of level L7 in the Bergant_2023_adapted search: where they come from.

Question: dpr_evidence.py keeps the DPR-specific peptides that pass its first seven filters (level
L7). For each of them: which DPR entries and DVGs contain it, on which segment and where on it,
whether it crosses the deletion junction, how long the peptide, the DPR entry, the deletion and the
DVG are, how many sequencing reads support the DVG, in which conditions it was identified, and
whether the full-length segment already encodes it in another reading frame.

Inputs (read only):
- analysis_of_results/tables/: dpr_peptides.tsv, dpr_decoys.tsv, dpr_evidence.tsv, all written by
  dpr_evidence.py (run it first)
- parameter/additional_proteins.fasta (DPR entries and VIRAL_* proteins), parameter/design.txt
- parameter/dvg/: PR8_3frame_DPRs.fasta.gz, Bergant2023_all.csv.gz, PR8_segments.fasta; origin
  and SHA-256 in parameter/dvg/README.md, checked here
- optional: Flu_H1N1_PR8.fasta (UniProt PR8) from the data folders that dpr_evidence.py searches,
  only for the PB1-F2 and PA-X boxes of the genome map (the VIRAL_* entries lack both)
Outputs: analysis_of_results/dpr_L7_peptides.md and dpr_L7_candidates.csv (in git; the CSV has one
row per L7 peptide with a candidate ID L7_001..., ordered by segment, class and position: the
peptide, its best main-search PEP and its DPR entries (I = L, tryptic in the entry); the full details are
in tables/dpr_l7_peptides.tsv); figures/dpr_l7_*.png and tables/dpr_l7_*.tsv (not in git).
Paths are printed relative to the project folder. The output
folder follows DPR_OUT_DIR, as in dpr_evidence.py.

Definitions:
- L7 peptide: a DPR-specific target peptide that passes filters 1-7 of dpr_evidence.py (level >= 7
  in tables/dpr_peptides.tsv). L8 and L9 add ">= 3 runs" and "one spectrum without deamidation".
- DPR entries of a peptide: the PR8_3frame_uniq_* entries in which it is a tryptic peptide (column
  "DPR entries" of dpr_peptides.tsv). Each entry is the unique sequence of one or more DPR ORFs
  (records of PR8_3frame_DPRs.fasta), and each ORF belongs to one DVG.
- DVGs of a peptide: the DVGs of all ORFs whose sequence is one of its DPR entries.
- position: the peptide is located in its ORF, and the ORF in the three-frame translation of the DVG
  sequence (Bergant2023_all.csv: segment nt 1..Start, then nt End..end; nt Start+1..End-1 are
  deleted). DVG nt p lies at segment nt p (p <= Start) or p + End - Start - 1 (p > Start).
- crosses the junction: the peptide's codons include DVG nt Start and Start+1, i.e. residues from
  both sides of the deletion, or the codon the deletion fuses.
- full-length frame: the peptide occurs in a three-frame translation of the full-length segment, so
  ordinary viral mRNA can encode it and no DVG is needed. The frame is given relative to the main
  ORF of the segment (+1 = shifted by one nt, the frame of PB1-F2 relative to PB1).
- DVG peptide: needs a DVG (not full-length frame) and crosses the junction of at least one
  of its DVGs. Positions, deletion sizes and DVG lengths of the other peptides are not drawn from
  DVGs: a full-length-frame peptide is placed at its position on the full-length segment.
- DVG of the peptide: the DVG whose junction the peptide crosses. A few peptides fit several DVGs
  (junctions a few nt apart, or a peptide that reaches only a few nt past the junction, so DVGs
  that differ beyond those nt give the same peptide); the tables then
  use the one with the most reads (sum over the three replicates; ties: the smaller Start) for
  position, lengths and reads, list the others under "other junction DVGs", and the deletion
  figure draws all of them. Deletion size = End - Start - 1; DVG length = segment length -
  deletion size. Splice motif: the deleted part begins with GT and ends with AG (as an intron
  would), at the junction as ViReMa reports it; such a junction may be an alternatively spliced
  mRNA rather than a deletion.
- expected for random matches: if a DPR-specific peptide were a random match, the chance to land in
  an entry is proportional to the entry's length. The expected share of a read class is therefore
  the length-weighted share of DPR entries whose DVG with the most reads falls into that class.
- runs per condition: experiments with a main-search identification (MSMS, MULTI-MSMS), counted as
  in dpr_evidence.py (RSIG_3rem counts as an RSIG run).

Usage (from any directory):  python3 <path to>/scripts/dpr_l7_peptides.py
"""
import gzip
import hashlib
import math
import re
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

SCRIPTS_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPTS_DIR))
import dpr_evidence as de  # noqa: E402  (plot style, filters and helpers of the main analysis)

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.colors import BoundaryNorm, ListedColormap  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch, Rectangle  # noqa: E402

LEVEL = 7
DVG_DIR = de.PROJECT_DIR / "parameter" / "dvg"
DVG_FILES = {  # key: (file, SHA-256 of the uncompressed content)
    "orfs": ("PR8_3frame_DPRs.fasta.gz",
             "363e47773d29ac7854fe25f04f49393581d420116581f28faeefccee1f3ffede"),
    "dvgs": ("Bergant2023_all.csv.gz",
             "34d619c5027978fbd1c4cf01a72b78793f6167ac87de154fc475ff1618a8ca2b"),
    "segments": ("PR8_segments.fasta",
                 "c224edeb03eea7fe969b3f0d350719dc83909ac77d90021f37e9d0d643be247b"),
}
SEGMENTS = ["PB2", "PB1", "PA", "HA", "NP", "NA", "M", "NS"]          # segment 1..8
MAIN_PROTEIN = dict(PB2="PB2", PB1="PB1", PA="PA", HA="HA", NP="NP", NA="NA", M="M1", NS="NS1")
EXTRA_PROTEINS = dict(PB1=["PB1-F2"], PA=["PA-X"], M=["M2"], NS=["NEP"])
REPLICATES = ["PR8wt_1", "PR8wt_2", "PR8wt_3"]
READ_CLASSES = [("1 read", 1, 1), ("2-9 reads", 2, 9), (">= 10 reads", 10, math.inf)]
READ_COLORS = ["#9ec5f4", "#3987e5", "#184f95"]
FULL_FRAME_LABEL = "full-length frame (no DVG needed)"
SURFACE, INK, INK2, MUTED, GRID, AXIS = de.SURFACE, de.INK, de.INK2, de.MUTED, de.GRID, de.AXIS

CODON = {a + b + c: aa for (a, b, c), aa in zip(
    ((a, b, c) for a in "TCAG" for b in "TCAG" for c in "TCAG"),
    "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG")}


# ---------------------------------------------------------------- inputs
def read_checked(name):
    file, expected = DVG_FILES[name]
    path = DVG_DIR / file
    if not path.exists():
        de.fail(f"{de.rel(path)} missing (see parameter/dvg/README.md)")
    raw = gzip.open(path, "rb").read() if path.suffix == ".gz" else path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != expected:
        de.fail(f"{de.rel(path)}: SHA-256 differs from parameter/dvg/README.md")
    return raw.decode()


def parse_fasta(text):
    out, header, seq = [], None, []
    for line in text.splitlines():
        if line.startswith(">"):
            if header is not None:
                out.append((header, "".join(seq)))
            header, seq = line[1:].strip(), []
        elif line.strip():
            seq.append(line.strip())
    if header is not None:
        out.append((header, "".join(seq)))
    return out


def three_frames(nt):
    nt = nt.upper().replace("U", "T")
    return [de.L("".join(CODON.get(nt[k:k + 3], "X") for k in range(f, len(nt) - 2, 3)))
            for f in range(3)]


def read_table(name):
    path = de.TABLE_DIR / name
    if not path.exists():
        de.fail(f"{de.rel(path)} missing: run scripts/dpr_evidence.py first")
    skip = 1 if path.open().readline().startswith("# cache key") else 0
    return pd.read_csv(path, sep="\t", keep_default_na=False, skiprows=skip, low_memory=False)


class Reference:
    """Segments, DVGs and DPR ORFs, with the link DPR entry -> ORFs -> DVGs."""

    def __init__(self):
        self.segment = {}
        for header, seq in parse_fasta(read_checked("segments")):
            m = re.search(r"segment (\d)", header)
            self.segment[SEGMENTS[int(m.group(1)) - 1]] = seq.upper()
        self.frames = {s: three_frames(seq) for s, seq in self.segment.items()}

        self.reads = defaultdict(lambda: dict.fromkeys(REPLICATES, 0))
        self.dvg_seq = {}
        lines = read_checked("dvgs").replace("\r", "").split("\n")
        head = lines[0].split(",")
        for line in lines[1:]:
            if not line:
                continue
            r = dict(zip(head, line.split(",")))
            key = (r["Segment"], int(r["Start"]), int(r["End"]))
            self.reads[key][r["Sample"]] += int(r["NGS_read_count"])
            self.dvg_seq.setdefault(key, r["Sequence"])
        self.reads = dict(self.reads)

        rx = re.compile(r"PR8_(.+?)_del_(\d+)_(\d+)_frame(\d)")
        self.orfs_of_seq = defaultdict(list)            # ORF sequence -> [(ORF id, DVG key)]
        n_orfs = 0
        for header, seq in parse_fasta(read_checked("orfs")):
            oid = header.split()[0]
            m = rx.match(oid)
            self.orfs_of_seq[seq].append((oid, (m.group(1), int(m.group(2)), int(m.group(3)))))
            n_orfs += 1
        self.n_orfs = n_orfs
        self.missing_dvgs = {k for v in self.orfs_of_seq.values() for _, k in v} - set(self.reads)

        own = parse_fasta(de.OWN_FASTA.read_text())
        self.entry_seq, self.entry_len, self.n_delvg = {}, {}, {}
        self.viral = {}
        for header, seq in own:
            eid = header.split()[0]
            if eid.startswith("PR8_3frame_uniq_"):
                self.entry_seq[eid] = seq
                f = de.dpr_fields(header)
                self.entry_len[eid], self.n_delvg[eid] = f["len"], f["n_delvg"]
            elif eid.startswith("VIRAL_"):
                self.viral[eid.split("_")[1]] = seq
        self.uniprot_note = "PB1-F2 and PA-X boxes: Flu_H1N1_PR8.fasta not found"
        for folder in de.DATA_DIRS:
            path = folder / "Flu_H1N1_PR8.fasta"
            if path.exists():
                for header, seq in parse_fasta(path.read_text()):
                    mnemonic = header.split("|")[2].split("_")[0] if header.count("|") >= 2 else ""
                    name = de.UNIPROT_NAMES.get(mnemonic, mnemonic)
                    self.viral.setdefault(name, seq)
                self.uniprot_note = f"PB1-F2 and PA-X boxes from {de.rel(path)}"
                break
        self.entry_dvgs = {e: sorted({k for _, k in self.orfs_of_seq.get(s, [])})
                           for e, s in self.entry_seq.items()}
        self.entries_without_orf = [e for e, d in self.entry_dvgs.items() if not d]
        self.n_delvg_mismatch = sum(len(self.entry_dvgs[e]) != n for e, n in self.n_delvg.items())
        self._dvg_frames = {}
        self.orf_tracks = self._orf_tracks()

    def total(self, dvg):
        return sum(self.reads.get(dvg, {}).values())

    def n_reps(self, dvg):
        return sum(v > 0 for v in self.reads.get(dvg, {}).values())

    def dvg_frames(self, dvg):
        if dvg not in self._dvg_frames:
            self._dvg_frames[dvg] = three_frames(self.dvg_seq[dvg])
        return self._dvg_frames[dvg]

    def main_frame(self, seg):
        return self.orf_tracks[seg][0][1] if self.orf_tracks.get(seg) else 0

    def splice_motif(self, dvg):
        seg, start, end = dvg
        s = self.segment[seg]
        return s[start:start + 2] == "GT" and s[end - 3:end - 1] == "AG"

    def _orf_tracks(self):
        """Segment -> [(protein, frame, nt from, nt to)] for the PR8 proteins; spliced or
        frameshifted proteins give one piece per exon or frame. Pieces of >= 8 residues are
        matched exactly; single differing residues are skipped, so the pieces of one frame merge."""
        tracks = {}
        for seg in SEGMENTS:
            out = []
            for prot in [MAIN_PROTEIN[seg]] + EXTRA_PROTEINS.get(seg, []):
                seq = de.L(self.viral.get(prot, ""))
                pieces = []
                pos = 0
                while pos < len(seq):
                    best = None
                    for f, t in enumerate(self.frames[seg]):
                        lo, hi = 8, len(seq) - pos
                        if t.find(seq[pos:pos + lo]) == -1:
                            continue
                        while lo < hi:                      # longest piece found in this frame
                            mid = (lo + hi + 1) // 2
                            if t.find(seq[pos:pos + mid]) != -1:
                                lo = mid
                            else:
                                hi = mid - 1
                        k = t.find(seq[pos:pos + lo])
                        if best is None or lo > best[0]:
                            best = (lo, f, k)
                    if best is None:
                        pos += 1
                        continue
                    n, f, k = best
                    a, b = f + 3 * k + 1, f + 3 * (k + n)
                    if pieces and pieces[-1][0] == f and 0 <= a - pieces[-1][2] <= 30:
                        pieces[-1] = (f, pieces[-1][1], b)
                    else:
                        pieces.append((f, a, b))
                    pos += n
                out += [(prot, f, a, b) for f, a, b in pieces]
            tracks[seg] = out
        return tracks


# ---------------------------------------------------------------- per-peptide description
def segment_pos(dvg, p):
    _, start, end = dvg
    return p if p <= start else p + end - start - 1


def locate(ref, pep, orf_seq, dvg):
    """(first nt, last nt) of the peptide on the DVG, or None."""
    q, orf = de.L(pep), de.L(orf_seq)
    j = orf.find(q)
    if j == -1:
        return None
    for f, t in enumerate(ref.dvg_frames(dvg)):
        k = t.find(orf)
        if k != -1:
            a = f + 3 * (k + j) + 1
            return a, a + 3 * len(q) - 1
    return None


def full_length_frames(ref, pep):
    """[(segment, description, nt from, nt to)] of the peptide in the full-length segments."""
    q = de.L(pep)
    hits = []
    for seg, frames in ref.frames.items():
        for f, t in enumerate(frames):
            k = t.find(q)
            if k != -1:
                rel = (f - ref.main_frame(seg)) % 3
                a, b = f + 3 * k + 1, f + 3 * (k + len(q))
                where = f"{rel:+d} frame" if rel else "main frame, outside the ORF"
                hits.append((seg, f"{seg} {where}, nt {a}-{b}", a, b))
    return hits


def read_class(n):
    for name, lo, hi in READ_CLASSES:
        if lo <= n <= hi:
            return name
    return ""


def new_residues(origin, detail, length):
    if origin == "junction":
        return 0
    if origin == "substitution":
        return 1
    if origin == "frame continuation":
        m = re.search(r"(\d+) new", detail)
        return int(m.group(1)) if m else np.nan
    return length


def describe(ref, row):
    pep = row["Sequence"]
    entries = [e for e in row["DPR entries"].split(";") if e]
    located = {}                                           # DVG -> (nt a, nt b, ORF id)
    for e in entries:
        for oid, dvg in ref.orfs_of_seq.get(ref.entry_seq[e], []):
            if dvg in located or dvg not in ref.dvg_seq:
                continue
            hit = locate(ref, pep, ref.entry_seq[e], dvg)
            if hit:
                located[dvg] = (*hit, oid)
    crossing = [d for d, (a, b, _) in located.items() if a <= d[1] < b]
    # most reads first; ties: the smaller Start
    crossing.sort(key=lambda d: (-ref.total(d), -ref.n_reps(d), d[1], d[2]))
    pool = crossing or sorted(located, key=lambda d: (-ref.total(d), -ref.n_reps(d), d[1], d[2]))
    chosen = pool[0] if pool else None
    full = full_length_frames(ref, pep)
    out = {
        "Sequence": pep, "length": len(pep), "origin": row["origin"],
        "origin detail": row["origin detail"],
        "new residues": new_residues(row["origin"], row["origin detail"], len(pep)),
        "level": int(row["level"]),
        "lost at": row["lost at"] or "passes all",
        "full-length frame": "; ".join(h[1] for h in full),
        "needs DVG": not full,
        "segment": "", "crosses junction": bool(crossing),
        "DVG peptide": bool(crossing) and not full,
        "n DPR entries": len(entries), "DPR entries": ";".join(entries),
        "shortest entry": min(entries, key=lambda e: (ref.entry_len[e], e)) if entries else "",
        "shortest entry length": min((ref.entry_len[e] for e in entries), default=np.nan),
        "n DVGs with the peptide": len(located),
        "DVGs with the peptide": ";".join(dvg_key(d) for d in sorted(
            located, key=lambda d: (-ref.total(d), d))),
        "n junction DVGs": len(crossing),
        "junction DVGs": ";".join(dvg_key(d) for d in crossing),
        "ORFs": ";".join(sorted(v[2] for v in located.values())),
    }
    segs = sorted({d[0] for d in located} | {h[0] for h in full}, key=SEGMENTS.index)
    out["segment"] = "/".join(segs)
    if chosen:
        a, b, oid = located[chosen]
        seg, start, end = chosen
        out.update({
            "DVG": dvg_key(chosen), "DVG ORF": oid,
            "other junction DVGs": ";".join(dvg_key(d) for d in crossing[1:]),
            "DVG Start": start, "DVG End": end, "deletion size": end - start - 1,
            "DVG length": len(ref.segment[seg]) - (end - start - 1),
            "peptide nt from": segment_pos(chosen, a), "peptide nt to": segment_pos(chosen, b),
            "DVG reads": ref.total(chosen), "DVG replicates": ref.n_reps(chosen),
            **{f"reads {r}": ref.reads[chosen][r] for r in REPLICATES},
            "DVG splice motif": ref.splice_motif(chosen),
        })
    out["map segment"] = chosen[0] if chosen else ""
    if full:                                   # position on the full-length segment instead
        out["map segment"] = full[0][0]
        out["peptide nt from"], out["peptide nt to"] = full[0][2], full[0][3]
    out["read class"] = read_class(out.get("DVG reads", 0)) if out["needs DVG"] \
        else FULL_FRAME_LABEL
    return out


def dvg_key(d):
    return f"{d[0]}:{d[1]}-{d[2]}"


def runs_per_condition(ev, conditions):
    main = ev[ev["Type"].isin(de.MAIN_TYPES) & ev["Decoy"].ne("+")]
    out = {}
    for seq, g in main.groupby("Sequence"):
        cond = Counter(de.condition_of(x) for x in g["Experiment"].unique())
        out[seq] = {c: cond.get(c, 0) for c in conditions}
    return out


def poisson_upper(k, conf=0.95):
    """One-sided upper confidence bound for a Poisson mean after observing k events."""
    def cdf(lam):
        return sum(math.exp(-lam) * lam ** i / math.factorial(i) for i in range(k + 1))
    lo, hi = 0.0, 10.0 + 10 * k
    for _ in range(100):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if cdf(mid) > 1 - conf else (lo, mid)
    return (lo + hi) / 2


def expected_read_shares(ref):
    w = Counter()
    for e, dvgs in ref.entry_dvgs.items():
        if dvgs:
            w[read_class(max(ref.total(d) for d in dvgs))] += ref.entry_len[e]
    tot = sum(w.values())
    return {name: w[name] / tot for name, _, _ in READ_CLASSES}


# ---------------------------------------------------------------- figures
def style_axis(ax, grid="x"):
    if grid:
        ax.grid(axis=grid, color=GRID, linewidth=0.8)
        ax.set_axisbelow(True)


def origin_legend(ax, extra=True, **kw):
    handles = [Patch(color=de.ORIGIN_COLORS[o], label=o) for o in de.ORIGINS]
    if extra:
        handles.append(Patch(facecolor=SURFACE, edgecolor=INK2, hatch="////",
                             label=FULL_FRAME_LABEL))
    ax.legend(handles=handles, **kw)


def figure_segments(df, ref):
    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(11, 3.9), sharey=True,
                                  gridspec_kw=dict(width_ratios=[1.35, 1], wspace=0.08))
    y = np.arange(len(SEGMENTS))[::-1]
    seg1 = df["segment"].str.split("/").str[0]
    left = np.zeros(len(SEGMENTS))
    for origin in de.ORIGINS:
        for needs, hatch in ((True, None), (False, "////")):
            vals = np.array([((seg1 == s) & (df["origin"] == origin) & (df["needs DVG"] == needs))
                             .sum() for s in SEGMENTS], dtype=float)
            ax.barh(y, vals, left=left, height=0.62, color=de.ORIGIN_COLORS[origin],
                    hatch=hatch, edgecolor=SURFACE, linewidth=1.0)
            left += vals
    for yi, v in zip(y, left):
        ax.text(v + 0.4, yi, f"{int(v)}", va="center", fontsize=9, color=INK2)
    ax.set_yticks(y, SEGMENTS)
    ax.tick_params(axis="y", length=0)
    ax.set_xlim(0, left.max() * 1.15 + 1)
    ax.set_xlabel(f"L{LEVEL} peptides")
    style_axis(ax)
    ax.set_title(f"L{LEVEL} peptides per segment", pad=30)
    origin_legend(ax, ncol=3, loc="lower left", bbox_to_anchor=(0, 1.0), fontsize=8,
                  handlelength=1.2, columnspacing=1.0)

    n_dvg = Counter(k[0] for k in ref.reads)
    n_dvg10 = Counter(k[0] for k in ref.reads if ref.total(k) >= 10)
    a = np.array([n_dvg[s] for s in SEGMENTS], dtype=float)
    b = np.array([n_dvg10[s] for s in SEGMENTS], dtype=float)
    ax2.barh(y, a, height=0.62, color=GRID, label="all DVGs")
    ax2.barh(y, b, height=0.62, color=MUTED, label="DVGs with >= 10 reads")
    for yi, v, v10 in zip(y, a, b):
        ax2.text(v + a.max() * 0.015, yi, f"{int(v):,} ({int(v10)})", va="center", fontsize=8.5,
                 color=INK2)
    ax2.set_xlim(0, a.max() * 1.3)
    ax2.set_xlabel("DVGs in the sequencing (PR8wt_1-3)")
    style_axis(ax2)
    ax2.set_title("DVGs per segment", pad=30)
    ax2.legend(ncol=2, loc="lower left", bbox_to_anchor=(0, 1.0), fontsize=8, handlelength=1.2)
    ax2.tick_params(axis="y", length=0)
    return de.save_fig(fig, "dpr_l7_segments")


def figure_genome_map(df, ref):
    """One row per peptide, sorted by position within each segment."""
    xmax = max(len(s) for s in ref.segment.values())
    drawn = df.dropna(subset=["peptide nt from"])
    per_seg = {s: drawn[drawn["map segment"] == s].sort_values(
        ["peptide nt from", "peptide nt to"], ascending=False) for s in SEGMENTS}
    rows = {s: {i: k for k, i in enumerate(g.index)} for s, g in per_seg.items()}
    nrows = {s: len(g) for s, g in per_seg.items()}
    heights = [nrows[s] + 2.6 for s in SEGMENTS]
    fig, axes = plt.subplots(len(SEGMENTS), 1, figsize=(11, 0.14 * sum(heights) + 1.6),
                             sharex=True, gridspec_kw=dict(height_ratios=heights, hspace=0.25))
    for ax, seg in zip(axes, SEGMENTS):
        L_seg = len(ref.segment[seg])
        ax.plot([1, L_seg], [-1.9, -1.9], color=AXIS, linewidth=1.2, solid_capstyle="butt")
        for k, (prot, f, a, b) in enumerate(ref.orf_tracks.get(seg, [])):
            main = prot == MAIN_PROTEIN[seg]
            yy = -1.25 if main else -0.55
            ax.add_patch(Rectangle((a, yy - 0.28), b - a + 1, 0.56, color=GRID if main else
                                   "#eeede8", linewidth=0))
            ax.text(a + 8, yy, prot, fontsize=6.5, color=INK2, va="center", ha="left")
        for i, r in per_seg[seg].iterrows():
            yy = rows[seg][i] + 0.6
            color = de.ORIGIN_COLORS[r["origin"]]
            fill = dict(color=color) if r["needs DVG"] else dict(facecolor=SURFACE,
                                                                 edgecolor=color, hatch="////")
            a, b = r["peptide nt from"], r["peptide nt to"]
            if r["DVG peptide"]:
                s, e = r["DVG Start"], r["DVG End"]
                ax.add_patch(Rectangle((a, yy - 0.32), s - a + 1, 0.64, linewidth=0.6, **fill))
                ax.add_patch(Rectangle((e, yy - 0.32), b - e + 1, 0.64, linewidth=0.6, **fill))
                ax.plot([s + 1, e], [yy, yy], color=color, linewidth=0.6, alpha=0.7)
            else:
                ax.add_patch(Rectangle((a, yy - 0.32), b - a + 1, 0.64, linewidth=0.6, **fill))
        ax.set_ylim(-2.4, max(nrows[seg], 1) + 0.4)
        ax.set_yticks([])
        ax.set_xlim(0, xmax + 20)
        for s in ("left", "top", "right"):
            ax.spines[s].set_visible(False)
        ax.spines["bottom"].set_visible(False)
        ax.tick_params(axis="x", length=0)
        ax.text(-0.012, 0.5, f"{seg}\n{len(per_seg[seg])}", transform=ax.transAxes, ha="right",
                va="center", fontsize=9, color=INK, fontweight="bold")
        ax.grid(axis="x", color=GRID, linewidth=0.5)
        ax.set_axisbelow(True)
    axes[-1].spines["bottom"].set_visible(True)
    axes[-1].tick_params(axis="x", length=3)
    axes[-1].set_xlabel("segment position (nt)")
    axes[0].set_title(f"Where the L{LEVEL} peptides lie on the segments (DVG peptides: on "
                      "their DVG)",
                      pad=34)
    handles = [Patch(color=de.ORIGIN_COLORS[o], label=o) for o in de.ORIGINS]
    handles += [Patch(facecolor=SURFACE, edgecolor=INK2, hatch="////", label=FULL_FRAME_LABEL),
                Line2D([], [], color=INK2, linewidth=0.6, label="deleted part (joins the two "
                       "halves of a DVG peptide)")]
    axes[0].legend(handles=handles, ncol=3, loc="lower left", bbox_to_anchor=(0, 1.0),
                   fontsize=7.5, handlelength=1.4, columnspacing=1.0)
    return de.save_fig(fig, "dpr_l7_genome_map")


def figure_lengths(df):
    panels = [("length", "peptide length (aa)", df),
              ("shortest entry length", "DPR entry length (aa, shortest entry)", df),
              ("deletion size", "deletion size of the peptide's DVG (nt)",
               df[df["DVG peptide"]]),
              ("DVG length", "length of the peptide's DVG (nt)", df[df["DVG peptide"]])]
    fig, axes = plt.subplots(2, 2, figsize=(11, 6.2), gridspec_kw=dict(hspace=0.55, wspace=0.12))
    rng = np.random.default_rng(1)
    for ax, (col, label, d) in zip(axes.flat, panels):
        for k, origin in enumerate(de.ORIGINS):
            g = d[d["origin"] == origin].dropna(subset=[col])
            yy = len(de.ORIGINS) - 1 - k + rng.uniform(-0.18, 0.18, len(g))
            needs = g["needs DVG"].to_numpy(bool)
            ax.scatter(g[col][needs], yy[needs], s=18, color=de.ORIGIN_COLORS[origin],
                       edgecolor=SURFACE, linewidth=0.4, zorder=3)
            ax.scatter(g[col][~needs], yy[~needs], s=18, facecolor=SURFACE,
                       edgecolor=de.ORIGIN_COLORS[origin], linewidth=1.0, zorder=3)
            if len(g):
                med = g[col].median()
                y0 = len(de.ORIGINS) - 1 - k
                ax.plot([med, med], [y0 - 0.3, y0 + 0.3], color=INK, linewidth=1.4, zorder=4)
        ax.set_yticks(range(len(de.ORIGINS))[::-1], [f"{o} ({(d['origin'] == o).sum()})"
                                                     for o in de.ORIGINS], fontsize=8.5)
        ax.tick_params(axis="y", length=0)
        ax.set_title(label, fontsize=10)
        style_axis(ax)
        if col in ("deletion size", "DVG length"):
            ax.set_xlim(left=0)
    for ax in axes[:, 1]:
        ax.set_yticklabels([])
    fig.suptitle(f"Lengths of the L{LEVEL} peptides, their DPR entries and DVGs (bar: median; open "
                 "circle: full-length frame; bottom row: DVG peptides only)",
                 x=0.07, y=0.99, ha="left", fontsize=10.5, fontweight="bold", color=INK)
    return de.save_fig(fig, "dpr_l7_lengths")


def figure_runs(df, runs, conditions):
    order = df.assign(seg1=df["segment"].str.split("/").str[0],
                      s=lambda d: d["seg1"].map(SEGMENTS.index),
                      o=lambda d: d["origin"].map(de.ORIGINS.index))
    order = order.sort_values(["s", "o", "runs main"], ascending=[True, True, False])
    M = np.array([[runs.get(q, {}).get(c, 0) for c in conditions] for q in order["Sequence"]])
    cmap = ListedColormap(de.RUN_RAMP)
    norm = BoundaryNorm(np.arange(-0.5, len(de.RUN_RAMP)), cmap.N)
    fig, ax = plt.subplots(figsize=(11, 0.2 * len(order) + 2.0))
    ax.imshow(np.minimum(M, len(de.RUN_RAMP) - 1), cmap=cmap, norm=norm, aspect="auto")
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            if M[i, j]:
                ax.text(j, i, M[i, j], ha="center", va="center", fontsize=6,
                        color=SURFACE if M[i, j] >= 4 else INK)
    labels = [f"{i.split('_')[1]}  {q[:28] + '…' if len(q) > 29 else q}"
              for i, q in zip(order["candidate ID"], order["Sequence"])]
    ax.set_yticks(range(len(order)), labels, fontsize=6.5, family="monospace")
    for t, o in zip(ax.get_yticklabels(), order["origin"]):
        t.set_color(de.ORIGIN_COLORS[o])
    ax.set_xticks(range(len(conditions)), conditions, fontsize=8)
    ax.xaxis.tick_top()
    ax.tick_params(length=0)
    for s in ax.spines.values():
        s.set_visible(False)
    segs = order["seg1"].tolist()
    for i in range(1, len(segs)):
        if segs[i] != segs[i - 1]:
            ax.axhline(i - 0.5, color=INK2, linewidth=0.8)
    for i, (seg, lvl, lost, needs) in enumerate(zip(segs, order["level"], order["lost at"],
                                                   order["needs DVG"])):
        if i == 0 or segs[i] != segs[i - 1]:
            n_seg = segs.count(seg)
            ax.text(-0.27, i - 0.5 + n_seg / 2, f"{seg}\n{n_seg}", fontsize=9, color=INK,
                    fontweight="bold", va="center", ha="right",
                    transform=ax.get_yaxis_transform())
        note = f"L{lvl}" + ("" if needs else "  full-length frame")
        ax.text(len(conditions) - 0.35, i, note, fontsize=6.5, va="center",
                color=INK if lvl == len(de.FILTERS) else INK2)
    ax.set_title(f"L{LEVEL} peptides: runs with a main-search identification per condition "
                 "(label colour = class; right: highest level reached)", pad=30)
    handles = [Patch(color=de.RUN_RAMP[k], label=str(k) if k < len(de.RUN_RAMP) - 1 else f"{k}+")
               for k in range(len(de.RUN_RAMP))]
    ax.legend(handles=handles, title="runs", ncol=len(handles), loc="upper left",
              bbox_to_anchor=(0, 0), borderaxespad=0.4, fontsize=7.5, title_fontsize=8)
    return de.save_fig(fig, "dpr_l7_runs_by_condition")


def figure_support(df, expected):
    need = df[df["needs DVG"]]
    rows = [("expected for random matches", expected)]
    for label, g in [(f"all L{LEVEL} peptides that need a DVG", need)] + \
            [(o, need[need["origin"] == o]) for o in de.ORIGINS]:
        if len(g):
            rows.append((f"{label} ({len(g)})",
                         {n: (g["read class"] == n).mean() for n, _, _ in READ_CLASSES}))
    fig, ax = plt.subplots(figsize=(10, 0.5 * len(rows) + 1.7))
    y = np.arange(len(rows))[::-1]
    for yi, (label, shares) in zip(y, rows):
        left = 0.0
        for (name, _, _), color in zip(READ_CLASSES, READ_COLORS):
            v = shares[name]
            ax.barh(yi, v, left=left, height=0.62, color=color, edgecolor=SURFACE)
            if v >= 0.06:
                ax.text(left + v / 2, yi, f"{v:.0%}", ha="center", va="center", fontsize=8,
                        color=INK if color == READ_COLORS[0] else SURFACE)
            left += v
    ax.set_yticks(y, [r[0] for r in rows], fontsize=9)
    ax.get_yticklabels()[0].set_fontstyle("italic")
    ax.tick_params(axis="y", length=0)
    ax.set_xlim(0, 1)
    ax.xaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:.0%}"))
    n_full = int((~df["needs DVG"]).sum())
    ax.set_xlabel("share of peptides by the read count of their DVG (reads summed over "
                  f"PR8wt_1-3)\nnot shown: {n_full} peptides encoded by the full-length segment in "
                  "another reading frame (they need no DVG)", fontsize=9)
    ax.set_title("How strongly the sequencing supports the DVG behind each peptide", pad=26)
    ax.legend(handles=[Patch(color=c, label=n) for (n, _, _), c in zip(READ_CLASSES, READ_COLORS)],
              ncol=3, loc="lower left", bbox_to_anchor=(0, 1.0), fontsize=8.5, handlelength=1.2)
    return de.save_fig(fig, "dpr_l7_dvg_support")


def figure_deletions(df, ref):
    fig, axes = plt.subplots(2, 4, figsize=(11, 5.8), gridspec_kw=dict(hspace=0.42, wspace=0.28))
    cross = df[df["DVG peptide"]]
    for ax, seg in zip(axes.flat, SEGMENTS):
        keys = [k for k in ref.reads if k[0] == seg]
        if keys:
            tot = np.array([ref.total(k) for k in keys], dtype=float)
            ax.scatter([k[1] for k in keys], [k[2] for k in keys], s=2 + 5 * np.log10(tot) ** 2,
                       color=AXIS, alpha=0.35, linewidth=0, zorder=2, rasterized=True)
        g = cross[cross["map segment"] == seg]
        for _, r in g.iterrows():
            dvgs = [d.split(":")[1].split("-") for d in r["junction DVGs"].split(";")]
            ax.scatter([int(s) for s, _ in dvgs], [int(e) for _, e in dvgs], s=26,
                       color=de.ORIGIN_COLORS[r["origin"]], edgecolor=INK, linewidth=0.5,
                       zorder=3)
        L_seg = len(ref.segment[seg])
        ax.plot([0, L_seg], [0, L_seg], color=GRID, linewidth=0.8, zorder=1)
        ax.set_xlim(0, L_seg)
        ax.set_ylim(0, L_seg)
        ax.set_title(seg, fontsize=10)
        # bottom right is always empty: a deletion ends after it starts
        ax.text(0.97, 0.04, f"{len(keys):,} DVGs\n{len(g)} DVG peptide{'s' if len(g) != 1 else ''}",
                transform=ax.transAxes, ha="right", va="bottom", fontsize=7.5, color=INK2)
        ax.tick_params(labelsize=7)
        style_axis(ax, grid="both")
    for ax in axes[1]:
        ax.set_xlabel("Start: last nt before the deletion", fontsize=8)
    for ax in axes[:, 0]:
        ax.set_ylabel("End: first nt after it", fontsize=8)
    grey = [Line2D([], [], marker="o", linestyle="", color=AXIS,
                   label="every DVG in the sequencing (size: reads)")]
    classes = [Line2D([], [], marker="o", linestyle="", color=de.ORIGIN_COLORS[o],
                      markeredgecolor=INK, markeredgewidth=0.5, label=o) for o in de.ORIGINS]
    leg = fig.legend(handles=grey, loc="lower left", bbox_to_anchor=(0.07, 0.935), fontsize=8,
                     frameon=False)
    fig.add_artist(leg)
    fig.legend(handles=classes, ncol=4, loc="lower left", bbox_to_anchor=(0.40, 0.935),
               fontsize=8, frameon=False, title="DVG of an L7 peptide, coloured by the class of "
               "the peptide:", title_fontsize=8, alignment="left")
    fig.suptitle("Deletion junctions: every DVG in the sequencing and the DVGs that the L"
                 f"{LEVEL} peptides need", x=0.07, y=1.03, ha="left", fontsize=11,
                 fontweight="bold", color=INK)
    return de.save_fig(fig, "dpr_l7_deletions")


# ---------------------------------------------------------------- report
def fmt_range(s):
    s = pd.to_numeric(s, errors="coerce").dropna()
    if s.empty:
        return "–"
    return f"{s.median():g} ({s.min():g}–{s.max():g})"


def dvg_label(r):
    if not r["needs DVG"]:
        return "– (full-length frame)"
    if pd.isna(r.get("DVG Start")):
        return "–"
    seg, s, e = r["DVG"].split(":")[0], int(r["DVG Start"]), int(r["DVG End"])
    mark = " ‡" if r.get("DVG splice motif") == True else ""  # noqa: E712 (NaN-safe)
    label = f"{seg} Δ{s + 1}–{e - 1} ({e - s - 1} nt){mark}"
    others = r.get("other junction DVGs")
    if isinstance(others, str) and others:
        for d in others.split(";"):
            seg, se = d.split(":")
            s, e = (int(x) for x in se.split("-"))
            label += f"; or {seg} Δ{s + 1}–{e - 1} ({e - s - 1} nt)"
    return label


def pos_label(r):
    if pd.isna(r.get("peptide nt from")):
        return "–"
    a, b = int(r["peptide nt from"]), int(r["peptide nt to"])
    if r["DVG peptide"]:
        return f"{a}–{int(r['DVG Start'])} / {int(r['DVG End'])}–{b}"
    return f"{a}–{b}"


def write_report(df, dec, ref, figs, tables, expected, runs, conditions, started):
    n = len(df)
    nd = len(dec)
    need = df[df["needs DVG"]]
    full = df[~df["needs DVG"]]
    neither = df[df["needs DVG"] & ~df["crosses junction"]]
    out = []
    w = out.append
    w(f"# DPR-specific peptides at level L{LEVEL}\n")
    w(f"Generated by `scripts/dpr_l7_peptides.py` on {time.strftime('%Y-%m-%d')} from the tables "
      "of `scripts/dpr_evidence.py` (see `answers.md`) and the DVG files in `parameter/dvg/`. "
      "Figures and tables are in `figures/` and `tables/` (not in git). Definitions are in the "
      "docstring of the script.\n")

    w("## 1. What L7 means\n")
    w(f"L{LEVEL} keeps the DPR-specific peptides that pass the first {LEVEL} filters of "
      "`dpr_evidence.py`:\n")
    w(de.md_table([(f"{i + 1}", name, rule) for i, (_, name, rule) in
                   enumerate(de.FILTERS[:LEVEL])], ["#", "Filter", "Rule"]) + "\n")
    n8 = int((df["level"] >= LEVEL + 1).sum())
    n9 = int((df["level"] >= len(de.FILTERS)).sum())
    up = poisson_upper(nd)
    w(f"- **{n} target peptides and {nd} decoys** pass. The decoys estimate that about {nd} of "
      f"the {n} peptides are random matches ({nd / n:.1%}); with {nd} decoys observed, up to "
      f"about {up:.0f} are compatible (one-sided 95 % bound), i.e. up to {up / n:.0%}.")
    w(f"- {n8} of them also pass filter 8 (≥ 3 runs) and {n9} pass all {len(de.FILTERS)} "
      "filters.")
    w(f"- **{len(need)} peptides need a DVG**: they cross a deletion junction"
      + (f" ({len(neither)} do not, see below)" if len(neither) else "")
      + f". **{len(full)} are also encoded by the full-length segment in another reading frame** "
      "and can come from ordinary viral mRNA:\n")
    if len(full):
        w(de.md_table([(f"`{r['Sequence']}`", r["origin"], r["full-length frame"], f"L{r['level']}")
                       for _, r in full.iterrows()],
                      ["Peptide", "Class", "Encoded by", "Level reached"]) + "\n")
    if len(neither):
        w("Peptides that need a DVG but do not cross a junction of any of their DVGs (unexpected; "
          "check them): " + ", ".join(f"`{s}`" for s in neither["Sequence"]) + "\n")

    w("## 2. Segments and classes\n")
    seg1 = df["segment"].str.split("/").str[0]
    rows = []
    n_dvg = Counter(k[0] for k in ref.reads)
    for s in SEGMENTS:
        g = df[seg1 == s]
        rows.append([s] + [int((g["origin"] == o).sum()) for o in de.ORIGINS]
                    + [len(g), int((~g["needs DVG"]).sum()), f"{n_dvg[s]:,}"])
    rows.append(["**all**"] + [int((df["origin"] == o).sum()) for o in de.ORIGINS]
                + [n, len(full), f"{len(ref.reads):,}"])
    w(de.md_table(rows, ["Segment"] + de.ORIGINS + ["L7 peptides", "of them full-length frame",
                                                     "DVGs in the sequencing"]) + "\n")
    multi = df[df["segment"].str.contains("/")]
    if len(multi):
        w("Peptides assigned to more than one segment are counted under the first: "
          + ", ".join(f"`{r['Sequence']}` ({r['segment']})" for _, r in multi.iterrows()) + "\n")
    w(f"![L7 peptides per segment]({figs['segments']})\n")
    w(f"*Peptides per segment and class (hatched: full-length frame), next to the DVGs per segment "
      "in the sequencing (in brackets: DVGs with ≥ 10 reads). The segment of a peptide comes from "
      "its DVGs, or for a full-length-frame peptide from the segment that encodes it.*\n")

    w("## 3. Positions on the segments\n")
    jp = df[df["DVG peptide"]]
    several = jp[jp["n junction DVGs"] > 1]
    w(f"**DVG peptides and their DVG.** {len(jp)} of the {n} L7 peptides need a DVG and cross its "
      f"deletion junction; they are called DVG peptides below (the other {n - len(jp)} are "
      f"full-length-frame peptides). {int((jp['n junction DVGs'] == 1).sum())} of them cross the "
      "junction of exactly one DVG, which is then simply the DVG of the peptide."
      + (f" {len(several)} fit several DVGs: the junctions lie a few nt apart, or the "
         "peptide reaches only a few nt past the junction, so DVGs that differ beyond those nt "
         "give the same peptide: "
         + "; ".join(f"`{r['Sequence']}` ({r['junction DVGs'].replace(';', ', ')})"
                     for _, r in several.iterrows())
         + ". The deletion plot draws all of them; tables and the position map use the one with "
         "the most reads (on a tie, the one whose deletion starts first)." if len(several)
         else "") + "\n")
    w(f"![Positions of the L7 peptides]({figs['genome']})\n")
    w("*One row per peptide, at its position on the segment. A DVG peptide is drawn on its DVG, "
      "as two pieces joined by a thin line across the deleted part. Hatched: full-length-frame "
      "peptides, at their position on the full-length segment. Grey boxes: the PR8 proteins of "
      "the segment (lower row: main ORF; upper row: PB1-F2, PA-X, M2, NEP, one box per exon or "
      f"frame; {ref.uniprot_note}).*\n")
    w(f"![Deletion junctions]({figs['deletions']})\n")
    w("*Every DVG of the sequencing as a grey dot at its deletion start and end (size: reads). "
      "Coloured: the DVG of each DVG peptide, coloured by the class of the peptide (the colour "
      "describes the peptide, not the DVG).*\n")

    w("## 4. Lengths\n")
    cross = df[df["DVG peptide"]]
    rows = []
    for label, g, gc in [("all", df, cross)] + [(o, df[df["origin"] == o],
                                                 cross[cross["origin"] == o]) for o in de.ORIGINS]:
        rows.append([label, len(g), fmt_range(g["length"]), fmt_range(g["new residues"]),
                     fmt_range(g["shortest entry length"]), fmt_range(gc["deletion size"]),
                     fmt_range(gc["DVG length"])])
    w(de.md_table(rows, ["Class", "Peptides", "Peptide length (aa)", "New residues",
                         "DPR entry length (aa)", "Deletion size (nt)", "DVG length (nt)"]) + "\n")
    w("Median (range). New residues: the part of the peptide not found in a viral protein "
      "(junction 0, substitution 1, frame continuation as in its description, no viral anchor the "
      "whole peptide). DPR entry: the shortest entry containing the peptide. Deletion and DVG: "
      "the DVG of the peptide, for DVG peptides only.\n")
    w(f"![Lengths]({figs['lengths']})\n")

    w("## 5. Sequencing support of the DVGs\n")
    rows = [["expected for random matches", "–"] + [f"{expected[c]:.0%}" for c, _, _ in
                                                    READ_CLASSES]]
    for label, g in [(f"L{LEVEL} peptides that need a DVG", need)] + \
            [(o, need[need["origin"] == o]) for o in de.ORIGINS]:
        rows.append([label, len(g)] + [f"{(g['read class'] == c).sum()} "
                                       f"({(g['read class'] == c).mean():.0%})" if len(g) else "–"
                                       for c, _, _ in READ_CLASSES])
    w(de.md_table(rows, ["", "Peptides"] + [c for c, _, _ in READ_CLASSES]) + "\n")
    rep3 = int((need["DVG replicates"] == 3).sum())
    w(f"Read class of the peptide's DVG (reads summed over PR8wt_1–3). {rep3} of the {len(need)} "
      "peptides have a DVG seen in all three replicates. If the peptides were random matches "
      "to the DPR entries, their DVGs would fall into the read classes as in the first row. "
      "Peptides of real DPRs should come preferentially from DVGs with many reads; a share of "
      "one-read DVGs at or above the random expectation means the sequencing does not add support. "
      "The sequencing comes from separate infections (ENA PRJEB54734), so it shows which DVGs the "
      "virus forms, not which were present in the proteomics samples.\n")
    w(f"![DVG support]({figs['support']})\n")
    top = need.sort_values(["DVG reads", "DVG replicates"], ascending=False).head(10)
    w("The ten peptides whose DVGs have the most reads:\n")
    w(de.md_table([(f"`{r['Sequence']}`", r["origin"], dvg_label(r), int(r["DVG reads"]),
                    " / ".join(str(int(r[f"reads {x}"])) for x in REPLICATES))
                   for _, r in top.iterrows()],
                  ["Peptide", "Class", "DVG", "Reads", "Reads PR8wt_1 / 2 / 3"]) + "\n")
    spl = jp[jp["DVG splice motif"] == True]  # noqa: E712
    w(f"‡ splice motif: the deleted part begins with GT and ends with AG, as an intron would. "
      f"{len(spl)} of the {len(jp)} DVG peptides {'has' if len(spl) == 1 else 'have'} such a "
      "DVG"
      + (": " + ", ".join(f"`{q}` with {dvg_label(r).replace(' ‡', '')}"
                          for q, (_, r) in zip(spl["Sequence"], spl.iterrows())) if len(spl)
         else "")
      + ". These junctions may be alternatively spliced mRNAs rather than deletions; ViReMa "
      "reports both the same way.\n")

    w("## 6. Detection per condition\n")
    rows = []
    for c in conditions:
        k = sum(1 for q in df["Sequence"] if runs.get(q, {}).get(c, 0))
        rows.append([c, k])
    w(de.md_table(rows, ["Condition", f"L{LEVEL} peptides with a main-search identification"])
      + "\n")
    w(f"![Runs per condition]({figs['runs']})\n")

    w(f"## 7. All {n} peptides\n")
    w("Ordered by candidate ID (segment, class, position on the segment); the same IDs are used "
      "in `dpr_L7_candidates.csv`. Position: segment nt of the peptide on its DVG, the "
      "part before and after the deletion; for a full-length-frame peptide its position on the "
      "full-length segment. DVG: the deleted nt (Δ) and the deletion size; ‡ splice motif "
      "(section 5); \"or\" lists further DVGs that give the same peptide (section 3). DVGs with "
      "it: all DVGs whose DPR ORFs contain the peptide (for a full-length-frame peptide every DVG "
      "that keeps its region). Reads: of the (first) DVG, PR8wt_1 / 2 / 3. Runs: runs with a "
      "main-search identification. "
      "Entry: the shortest DPR entry with the peptide (number without the prefix "
      "`PR8_3frame_uniq_`), its length and the number of entries.\n")
    srt = df.sort_values("candidate ID")
    for s in SEGMENTS:
        g = srt[srt["map segment"] == s]
        if g.empty:
            continue
        w(f"### {s} ({len(g)})\n")
        trows = []
        for _, r in g.iterrows():
            reads = ("full-length frame" if not r["needs DVG"] else
                     " / ".join(str(int(r[f"reads {x}"])) for x in REPLICATES)
                     if not pd.isna(r.get("reads PR8wt_1")) else "–")
            trows.append([r["candidate ID"], f"`{r['Sequence']}`", r["length"], r["origin"],
                          r["origin detail"],
                          f"L{r['level']}", pos_label(r), dvg_label(r),
                          r["n DVGs with the peptide"], reads,
                          r["runs main"], r["conditions MS/MS"].replace(",", ", "),
                          f"{float(r['best PEP']):.1e}",
                          f"{r['shortest entry'].replace('PR8_3frame_uniq_', '')} "
                          f"({int(r['shortest entry length'])} aa; {r['n DPR entries']})"])
        w(de.md_table(trows, ["ID", "Peptide", "aa", "Class", "Description", "Level",
                              "Position (nt)",
                              "DVG", "DVGs with it", "Reads", "Runs", "Conditions", "Best PEP",
                              "Entry"]) + "\n")

    w("## 8. DPR entries with several L7 peptides\n")
    ent = defaultdict(list)
    for _, r in df.iterrows():
        for e in r["DPR entries"].split(";"):
            ent[e].append(r["Sequence"])
    combos = defaultdict(list)                       # peptide combination -> entries
    for e, p in ent.items():
        if len(p) > 1:
            combos[tuple(sorted(p))].append(e)
    if combos:
        full_set = set(full["Sequence"])
        rows, n_indep = [], 0
        for p, es in sorted(combos.items(), key=lambda x: (-len(x[0]), -len(x[1]), x[0])):
            lens = [ref.entry_len[e] for e in es]
            dvgs = {d for e in es for d in ref.entry_dvgs[e]}
            seq = de.L(ref.entry_seq[es[0]])
            span = {q: (seq.find(de.L(q)), seq.find(de.L(q)) + len(q)) for q in p}
            overlap = any(span[a][0] < span[b][1] and span[b][0] < span[a][1]
                          for i, a in enumerate(p) for b in p[i + 1:])
            # independent evidence: two DVG-requiring peptides that do not overlap
            dvg_needing = [q for q in p if q not in full_set]
            indep = any(not (span[a][0] < span[b][1] and span[b][0] < span[a][1])
                        for i, a in enumerate(dvg_needing) for b in dvg_needing[i + 1:])
            n_indep += indep
            rows.append([", ".join(f"`{q}`" + (" †" if q in full_set else "") for q in p),
                         "yes" if overlap else "no", "yes" if indep else "no",
                         len(es), f"{min(lens)}–{max(lens)}" if len(es) > 1 else f"{lens[0]}",
                         len(dvgs), ", ".join(es[:3]) + (" …" if len(es) > 3 else "")])
        w("Entries are grouped by the combination of L7 peptides they contain. Two peptides of "
          "one entry are independent evidence for that DPR only if both need a DVG (not † = "
          "full-length frame) and they do not overlap in the entry (overlapping peptides, e.g. "
          "with and without the N-terminal Met or a missed cleavage, cover the same residues). "
          f"**{n_indep} of {len(combos)} combinations** meet both conditions.\n")
        w(de.md_table(rows, ["L7 peptides", "Overlap", "Independent", "Entries",
                             "Entry length (aa)", "DVGs", "Entries (first 3)"]) + "\n")
    else:
        w("None: every DPR entry contains at most one L7 peptide.\n")

    w(f"## 9. The {nd} decoys at L{LEVEL}\n")
    if nd:
        w(de.md_table([(f"`{r['Sequence']}`", f"L{r['level']}", r["lost at"] or "passes all",
                        r["runs main"], r["conditions MS/MS"].replace(",", ", "))
                       for _, r in dec.iterrows()],
                      ["Decoy", "Level reached", "Lost at", "Runs", "Conditions"]) + "\n")

    w("## Files\n")
    w("\n".join(f"- `{t}`" for t in tables) + "\n")
    w(f"Consistency checks: {ref.n_orfs:,} DPR ORFs, {len(ref.entry_seq):,} DPR entries "
      f"({len(ref.entries_without_orf)} without ORF, {ref.n_delvg_mismatch} with an `n_delvg` that "
      f"differs from the ORFs), {len(ref.missing_dvgs)} ORF DVGs missing from the read table.\n")
    path = de.OUT_DIR / "dpr_L7_peptides.md"
    path.write_text("\n".join(out))
    print(f"report written: {de.rel(path)} ({time.time() - started:.0f} s)")


# ---------------------------------------------------------------- candidate list
def assign_ids(df):
    """Candidate IDs L7_001...: ordered by segment (PB2..NS), class, position on the segment."""
    key = df.assign(_s=df["map segment"].map(lambda s: SEGMENTS.index(s) if s in SEGMENTS
                                             else len(SEGMENTS)),
                    _o=df["origin"].map(de.ORIGINS.index),
                    _p=df["peptide nt from"].fillna(1e9))
    order = key.sort_values(["_s", "_o", "_p", "Sequence"]).index
    ids = {i: f"L{LEVEL}_{k:03d}" for k, i in enumerate(order, 1)}
    df.insert(0, "candidate ID", [ids[i] for i in df.index])
    return df.loc[order].reset_index(drop=True)


def write_candidates(df):
    """analysis_of_results/dpr_L7_candidates.csv: candidate ID, peptide and its DPR entries."""
    rows = [{"candidate_id": r["candidate ID"], "peptide_sequence": r["Sequence"],
             "best_pep": r["best PEP"],                 # lowest main-search PEP (filter 3)
             "all_dpr_entries": ";".join(e for e in r["DPR entries"].split(";") if e)}
            for _, r in df.iterrows()]
    path = de.OUT_DIR / "dpr_L7_candidates.csv"
    pd.DataFrame(rows).to_csv(path, index=False)
    print(f"table written: {de.rel(path)}")
    return path.relative_to(de.OUT_DIR).as_posix()


# ---------------------------------------------------------------- main
def main():
    started = time.time()
    design = pd.read_csv(de.DESIGN, sep="\t")
    conditions = list(dict.fromkeys(de.condition_of(e) for e in design["Experiment"]))
    peps = read_table("dpr_peptides.tsv")
    decs = read_table("dpr_decoys.tsv")
    ev = read_table("dpr_evidence.tsv")
    peps["level"] = peps["level"].astype(int)
    decs["level"] = decs["level"].astype(int)
    sel = peps[peps["level"] >= LEVEL].copy()
    dec = decs[decs["level"] >= LEVEL].copy()
    print(f"L{LEVEL}: {len(sel)} target peptides, {len(dec)} decoys")

    print("reading the DVG files ...")
    ref = Reference()
    print(f"{len(ref.reads):,} DVGs, {ref.n_orfs:,} DPR ORFs, {len(ref.entry_seq):,} DPR entries")
    if ref.entries_without_orf:
        print(f"WARNING: {len(ref.entries_without_orf)} DPR entries have no ORF in "
              "PR8_3frame_DPRs.fasta")
    if ref.n_delvg_mismatch:
        print(f"WARNING: {ref.n_delvg_mismatch} DPR entries: n_delvg differs from their ORFs")
    if ref.missing_dvgs:
        print(f"WARNING: {len(ref.missing_dvgs)} DVGs of the ORFs are missing from the read table")

    rows = [describe(ref, r) for _, r in sel.iterrows()]
    df = pd.DataFrame(rows)
    keep = ["Sequence", "best PEP", "best score", "MS/MS spectra", "main-search spectra",
            "runs MS/MS", "runs main", "conditions MS/MS", "modified forms"]
    df = df.merge(sel[keep], on="Sequence", how="left")
    unplaced = df[df["n DVGs with the peptide"] == 0]
    if len(unplaced):
        print(f"WARNING: {len(unplaced)} peptides not located on any DVG: "
              + ", ".join(unplaced["Sequence"]))
    runs = runs_per_condition(ev, conditions)
    for c in conditions:
        df[f"runs {c}"] = df["Sequence"].map(lambda q: runs.get(q, {}).get(c, 0))
    expected = expected_read_shares(ref)
    df = assign_ids(df)

    tables = [write_candidates(df), de.save_table(df, "dpr_l7_peptides")]
    ent = defaultdict(list)
    for _, r in df.iterrows():
        for e in r["DPR entries"].split(";"):
            ent[e].append(r["Sequence"])
    tables.append(de.save_table(pd.DataFrame([{
        "entry": e, "length": ref.entry_len[e], "n DVGs": len(ref.entry_dvgs[e]),
        "DVGs": ";".join(f"{d[0]}:{d[1]}-{d[2]}" for d in ref.entry_dvgs[e]),
        "L7 peptides": len(p), "peptides": ";".join(p)} for e, p in sorted(ent.items())]),
        "dpr_l7_entries"))
    dv = defaultdict(set)                  # junction DVG -> DVG peptides that cross it
    for _, r in df[df["DVG peptide"]].iterrows():
        for d in r["junction DVGs"].split(";"):
            if d:
                dv[d].add(r["Sequence"])
    dv_rows = []
    for d, p in dv.items():
        seg, se = d.split(":")
        s, e = (int(x) for x in se.split("-"))
        key = (seg, s, e)
        dv_rows.append({"DVG": d, "segment": seg, "Start": s, "End": e,
                        "deletion size": e - s - 1,
                        "DVG length": len(ref.segment[seg]) - (e - s - 1),
                        "reads": ref.total(key), "replicates": ref.n_reps(key),
                        **{f"reads {x}": ref.reads[key][x] for x in REPLICATES},
                        "L7 peptides": len(p), "peptides": ";".join(sorted(p))})
    tables.append(de.save_table(pd.DataFrame(dv_rows).sort_values(
        ["L7 peptides", "reads"], ascending=False), "dpr_l7_dvgs"))

    figs = {"segments": figure_segments(df, ref), "genome": figure_genome_map(df, ref),
            "deletions": figure_deletions(df, ref), "lengths": figure_lengths(df),
            "support": figure_support(df, expected),
            "runs": figure_runs(df, runs, conditions)}
    write_report(df, dec, ref, figs, tables, expected, runs, conditions, started)


if __name__ == "__main__":
    main()
