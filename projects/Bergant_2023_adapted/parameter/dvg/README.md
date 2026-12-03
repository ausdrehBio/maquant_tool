# DVG files behind the DPR entries

`parameter/additional_proteins.fasta` contains the DPR entries `PR8_3frame_uniq_*`. Each entry is a unique
protein sequence, and its header doesn't say which DVG it came from. The files in this folder restore that
link. `analysis_of_results/scripts/dpr_l7_peptides.py` reads them and links entries to ORFs by sequence.

**These files cover only the previous version of `additional_proteins.fasta`.** That version had 58,397 DPR
entries (SHA-256 `ae402af6b0c35df220abe63f4c304fc7f81001981bf6764d670d05ae66982bf4`, in git up to commit
`9a565da`). The current version has 67,459 DPR entries. They include all 58,397 previous sequences, under new
IDs, plus 9,062 new sequences that have no ORF record here. `dpr_l7_peptides.py` reports those as entries
without ORF. Copying the matching `PR8_3frame_DPRs.fasta` from `first_paper_DPR_metastudy` closes the gap,
together with `Bergant2023_all.csv` if that changed too. The SHA-256 values in the script must then be updated.

They are copies from the repository `first_paper_DPR_metastudy`, folder
`DPR_generation/sophisticated_validation/Bergant2023/`, at commit `fa80f45` (2026-11-02). The two large
files are compressed with `gzip -9 -n`. The SHA-256 values below are those of the uncompressed originals;
the script checks them.

| File here | Original | SHA-256 of the original | Content |
|---|---|---|---|
| `PR8_3frame_DPRs.fasta.gz` | `PR8_3frame_DPRs.fasta` | `363e47773d29ac7854fe25f04f49393581d420116581f28faeefccee1f3ffede` | 213,277 DPR ORFs, one record per ORF before deduplication. The ID gives the segment, the DVG and the frame, for example `PR8_NP_del_412_1200_frame1_aug2`; the header also gives `junc_aa` and `span`. The `PR8_3frame_uniq_*` entries of the previous version are the unique sequences of these records. |
| `Bergant2023_all.csv.gz` | `Bergant2023_all.csv` | `34d619c5027978fbd1c4cf01a72b78793f6167ac87de154fc475ff1618a8ca2b` | ViReMa DVGs per sample: `Segment,Start,End,NGS_read_count,Sequence,Sample` for PR8wt_1–3 (ENA PRJEB54734, runs ERR9954764–ERR9954772). `Sequence` is the DVG: segment nt 1..Start followed by nt End..end, so nt Start+1..End-1 are deleted. The `Sequence` field ends in a stray carriage return. |
| `PR8_segments.fasta` | `PR8.fasta` | `c224edeb03eea7fe969b3f0d350719dc83909ac77d90021f37e9d0d643be247b` | The eight segments of A/Puerto Rico/8/34/Mount Sinai (GenBank AF389115–AF389122, segments 1–8), the reference of the DVG calls. |
