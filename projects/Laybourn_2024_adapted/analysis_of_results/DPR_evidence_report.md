# Are DPRs detectable in infected pig trachea? A re-analysis of the Laybourn et al. (2024) influenza proteomics data

*23 November 2026 · Data: PRIDE PXD052229 · Search: MaxQuant 2.9.0.0 (MaxDIA) · Full tables: `answers.md` in this folder · Companion report on cell-culture data: [Bergant_2023_adapted](../../Bergant_2023_adapted/analysis_of_results/DPR_evidence_report.md)*

## Summary

- We re-searched the published mass-spectrometry data of pig trachea (44 measurements: upper and lower trachea of 6 mock-inoculated, 8 swH1N1-infected and 8 huH1N1-infected pigs, 3 days after inoculation). We searched them against the usual pig and influenza proteins **plus 2,946 DPR sequences** derived from the swH1N1 genome, and asked which peptides can only have come from a DPR.
- At MaxQuant's standard error rate of 1 %, the search reports **a single such peptide**, `MNTQLHR`. Its best identification is in an **uninfected (mock) pig**, so it is not evidence for a DPR. **No peptide passes the filters.**
- The main reason is that **there is very little viral protein in this tissue**:
  - A typical swH1N1 sample yields 11 viral peptides.
  - Of the 1,155 peptides the swH1N1 proteins could give, 36 were identified (3 %).
  - Each DPR comes from one deletion variant and should be far less abundant than the ordinary viral proteins. Of the 3,882 peptides that only DPRs can give, one was identified (0.03 %).
- **The result is therefore inconclusive, not negative.** The data contain no evidence for DPRs, but the measurement is not sensitive enough to show that they are absent. The cell-culture data of Bergant et al. contain far more viral protein; there, 37 candidate peptides remained after the filters.
- The measurement method (DIA) required three changes to the analysis used for the Bergant data (Section 2):
  - there is no individual spectrum per peptide
  - MaxQuant reports no decoys for this method, so uninfected and huH1N1-infected pigs serve as negative controls
  - the search covered unmodified peptides only.
- There is a side effect. Adding the DPR sequences changes how the ordinary viral proteins are reported: PB1 appears, but mainly through a peptide found as often in uninfected as in infected pigs. Viral protein results should come from the standard search.

---

## 1. Data and approach

The data are the whole-tissue proteomics measurements of Laybourn et al. (2024), *Front Immunol* 15:1432743, deposited in PRIDE as PXD052229. Pigs were inoculated with a swine-adapted H1N1 virus (swH1N1, A/swine/Denmark/2017), a human-adapted H1N1 virus (huH1N1, A/Denmark/238/2020) or mock. Three days later, the upper and lower trachea were sampled. Each tissue sample was measured once by mass spectrometry; one measurement is called a **run**.

| Group | Pigs | Runs |
|---|---|---|
| control (mock) | 1–6 | 6 upper + 6 lower trachea |
| swH1N1 | 7–14 | 8 + 8 |
| huH1N1 | 19–26 | 8 + 8 |

We processed the data with **MaxQuant** (its DIA module, MaxDIA), using the same settings as in our reproduction of the published analysis (project Laybourn_2024), with one change: the DPR sequences were added to the reference sequences. The reference sequences are the pig proteome (UniProt, 48,349 entries), the 11 proteins of each of the two virus strains, and MaxQuant's standard list of laboratory contaminants.

The DPR sequences (`swH1N1_3frame_uniq_*`, 2,946 entries) are three-frame translations of swH1N1 deletion variants. Three of them are identical to the ordinary M1, NS1 and NEP proteins. The file as provided also held 11 copies of the ordinary swH1N1 proteins and 6 pig control proteins. We removed these 17, so that the search differs from the standard search by the DPR sequences only.

An analysis script then extracted every peptide that occurs only in DPR sequences and filtered these peptides step by step (Section 4).

## 2. What is different about this measurement

Section 2 of the [Bergant report](../../Bergant_2023_adapted/analysis_of_results/DPR_evidence_report.md) explains how proteomics identifies peptides. That explanation applies here, with one major difference: the measurement mode.

- **Bergant: data-dependent acquisition (DDA).** The instrument picks one peptide ion at a time, fragments it and records its own MS/MS spectrum. Each identification rests on one spectrum of one peptide.
- **Laybourn: data-independent acquisition (DIA).** The instrument does not pick peptides. It fragments everything within a wide mass window together and steps through the mass range window by window. Each spectrum is therefore a mixture of the fragments of many peptides. The software works from a **library**, a list of peptides with their expected fragments and retention times. For each library peptide it checks whether its fragments appear together, at the right time, in the mixed spectra. Here MaxQuant predicted the library from the protein sequences, so it contains every peptide the database could produce, DPR peptides included.

DIA measures many peptides reproducibly across samples. For the DPR question, it has four consequences:

1. **Fragments can be borrowed.** An identification rests on fragments that occur together in a mixed spectrum. Small fragments from the end of a peptide, for example the last three or four residues, are shared by every peptide that ends the same way. In DIA these can come from another peptide in the same window.
2. **Values everywhere.** MaxQuant reports a peptide that passes its 1 % error rate in *every* run where it has even weak support. A value in a run is therefore not an identification in that run. We count a peptide as **detected** in a run only if it reaches a q-value of at most 0.01 and a PEP of at most 0.1 there. This is the same rule as in our reproduction of the paper. The q-value is the error rate at which the identification would just be accepted. The PEP is the estimated probability that this identification is wrong.
3. **No decoys in the output.** MaxQuant uses decoys (reversed sequences, see Section 3 of the Bergant report) internally for DIA, but writes none to its result tables. They cannot be followed through the filters as in the Bergant analysis. Instead, we use the **negative-control animals**:
   - **Mock pigs:** a virus-derived peptide cannot be genuine in uninfected tissue.
   - **huH1N1 pigs:** this group has as many runs as the swH1N1 group and is infected tissue with an immune response. Yet not a single huH1N1-specific viral peptide is identified, and the DPR sequences derive from swH1N1. A DPR-specific peptide found there is a false match.

   Peptides found only in huH1N1 pigs, or only in mock pigs, go through the same filters as those found only in swH1N1 pigs. What survives estimates how many false peptides survive by chance. Unlike decoys, these controls also catch spectra of pig peptides that are missing from the database.
4. **No modified peptides.** The predicted library contains only unmodified peptides: not one of 77,487 peptides carries a modification, although oxidation, acetylation and deamidation were allowed in the settings. The same holds for all our searches of these data. Spectra of deamidated peptides (Section 2.3 of the Bergant report) therefore remain unexplained, and they can be assigned to a DPR sequence that has D or E at that position. In place of Bergant's two deamidation filters, we check each sequence for this directly (filter 6 below).

## 3. Which peptides count as DPR-specific

The definition is the same as in the Bergant analysis. A peptide counts as DPR-specific if all three of the following hold:

1. MaxQuant identified it at 1 % FDR.
2. It is a tryptic peptide of at least one DPR sequence.
3. It occurs nowhere in the pig, influenza (both strains) or contaminant sequences.

Each peptide is also placed in one of the four classes of the Bergant report (junction, frame continuation, substitution, no viral anchor), here relative to the swH1N1 proteins. As there, a viral anchor requires at least 5 residues matching a viral protein.

## 4. Filters and what each one removes

The filters are applied one after another, and each step keeps only the peptides that pass every filter so far.

| # | Filter | Requirement | Rationale |
|---|---|---|---|
| 1 | Detected in a run | q-value ≤ 0.01 and PEP ≤ 0.1 in at least one run | A value in a run is not an identification there (Section 2, point 2). |
| 2 | Not in mock | not detected in an uninfected pig | A virus-derived peptide cannot be genuine in uninfected tissue. |
| 3 | Not in huH1N1 | not detected in a huH1N1 pig | The DPR sequences derive from swH1N1, and huH1N1 tissue shows no strain-specific viral peptide. |
| 4 | PEP < 0.01 | best detection has an error probability below 1 % | The 1 % FDR admits individual identifications that are far less certain. |
| 5 | No isobaric twin | no known sequence of the same mass (within 10 ppm) that shares at least half of the peptide | The spectrum could equally come from that known peptide. |
| 6 | Not a deamidated known peptide | reading D as deamidated N and E as deamidated Q does not reproduce a known sequence | The library cannot explain deamidated peptides, so their spectra are free to match such a sequence (Section 2, point 4). |
| 7 | ≥ 3 runs | detected in at least 3 of the 44 runs | Reproducibility. |

| Step | After filter | Peptides left | Removed | huH1N1-only control | Mock-only control |
|---|---|---|---|---|---|
| L0 | MaxQuant 1 % FDR | 1 | – | | |
| L1 | Detected in a run | 1 | 0 | | |
| L2 | Not in mock | **0** | 1 | | |
| L3 | Not in huH1N1 | 0 | 0 | 0 | 0 |
| L4–L7 | remaining filters | 0 | 0 | 0 | 0 |

The cascade ends at the first biological check. The controls are empty as well: no DPR-specific peptide was found only in huH1N1 or only in mock pigs either. The two remaining sequence checks (5 and 6) would not have removed the one candidate: no known sequence matches its mass, and it contains no D or E.

## 5. The one candidate: `MNTQLHR`

**Origin.** In all five DPR sequences that contain it, `MNTQLHR` follows the HA sequence `…KVNSVIEK`. It begins with HA residues 403–406 (`MNTQ`) and continues with `LHR` from another reading frame, where ordinary HA continues with `FTAVGKEF…`. If genuine, it would cross a frame-shifting junction right after HA residue 406. Only four residues match HA, one fewer than the five required for a viral anchor, so the script classifies it as "no viral anchor".

**Evidence.**

- It has seven residues, the shortest length the search allows. Short peptides are the most prone to chance matches.
- It is detected in 2 of the 44 runs. The better identification is in the upper trachea of **mock pig 2**. The other is in swH1N1 pig 10, whose upper trachea has the fewest viral peptides of all eight swH1N1 upper-trachea samples (3, against up to 21).
- It falls just short of detection in one huH1N1 pig and one more mock pig.

| Run | Group | q-value | PEP | Detected |
|---|---|---|---|---|
| upper trachea, pig 2 | mock | 0.0026 | 0.012 | yes |
| upper trachea, pig 10 | swH1N1 | 0.0074 | 0.038 | yes |
| upper trachea, pig 19 | huH1N1 | 0.0209 | 0.158 | no |
| upper trachea, pig 3 | mock | 0.0220 | 0.149 | no |

**Fragments.** The fragments MaxQuant matched are mostly those from the C-terminal end: `LHR`, `QLHR` and `TQLHR`. Every peptide ending in `…QLHR` produces the first two of these, and nine pig peptides identified in the same search end that way (for example `NTLQLHR`). Only a few of the matched fragments are specific to this sequence.

**Conclusion.** A peptide whose best identification is in an uninfected animal, and which is not seen where viral protein is most abundant, is a chance match or a spectrum of a pig peptide missing from the database. It is not evidence for a DPR.

## 6. Why so little: viral protein in the tissue

Proteomics detects abundant proteins far more readily than rare ones. In these samples, even the ordinary viral proteins are near the limit of detection:

| Tissue | Group | Viral peptides detected per run, median (range) | Runs with ≥ 2 |
|---|---|---|---|
| upper trachea | mock | 0.5 (0–2) | 1 of 6 |
| upper trachea | swH1N1 | 11 (3–21) | 8 of 8 |
| upper trachea | huH1N1 | 1 (0–2) | 3 of 8 |
| lower trachea | mock | 1 (0–3) | 1 of 6 |
| lower trachea | swH1N1 | 10 (2–18) | 8 of 8 |
| lower trachea | huH1N1 | 1 (0–1) | 0 of 8 |

![Figure 1: viral and DPR-specific peptides detected per run](figures/dpr_viral_peptides_per_run.png)

*Figure 1. Number of viral peptides detected in each run, coloured by group. Diamonds mark the runs in which `MNTQLHR` was detected. Mock and huH1N1 runs show isolated viral peptides; Section 7 shows that these are mostly peptides the DPR sequences made the search accept.*

The detection rate makes the point more directly. The database could yield the following peptides, of which MaxQuant identified:

| Peptides | Possible in the search | Identified | Share |
|---|---|---|---|
| DPR-specific | 3,882 (from 2,639 DPR sequences) | 1 | 0.03 % |
| swH1N1 proteins (strain-specific or shared with huH1N1) | 1,155 | 36 | 3.1 % |
| huH1N1-specific | 409 | 0 | 0 % |

Only about one in thirty possible peptides of the ordinary swH1N1 proteins is found. A DPR-specific peptide comes from a single deletion variant and spans its junction or new reading frame. It is expected at a small fraction of the level of the ordinary viral proteins, so finding none is what the sensitivity of this measurement predicts.

The contrast with the Bergant data is large:

| | Bergant et al. (2023) | Laybourn et al. (2024) |
|---|---|---|
| Sample | human A549 cells infected in culture | pig trachea, 3 days after inoculation |
| Measurement | DDA | DIA |
| Runs (infected with the DPR-source strain) | 67 (43 PR8) | 44 (16 swH1N1) |
| DPR sequences in the search | 58,397 (PR8) | 2,946 (swH1N1) |
| DPR-specific peptides at 1 % FDR | 317 | 1 |
| After all filters | 37 | 0 |

In infected cell culture, viral proteins are abundant (in the standard Bergant search, NP alone had 11,372 identified spectra). In tissue, only part of the cells are infected, and the tissue contains many proteins of its own, so the viral share of all protein is much smaller. The 20-fold smaller DPR database also means fewer chances, both for genuine and for false DPR peptides.

## 7. Side effect: the ordinary viral proteins

As in the Bergant analysis, DPR sequences contain long stretches of the ordinary viral proteins, so MaxQuant's protein assembly merges them into the same protein groups. Here, both searches use the same 44 runs, so the two can be compared directly. Runs are counted where at least one peptide of the group is detected, as mock / swH1N1 / huH1N1 runs:

| Viral protein | Standard search (Laybourn_2024) | With DPR sequences |
|---|---|---|
| HA | 3 peptides; runs 0 / 9 / 0 | 6 peptides, one of them the DPR peptide `MNTQLHR` (its mock detection is the one counted here); runs 1 / 10 / 0 |
| M1 | 5 peptides; runs 1 / 13 / 0 | 5 peptides; runs 2 / 12 / 1 |
| NP | 11 peptides; runs 1 / 15 / 1 | 11 peptides; runs 1 / 15 / 1 |
| NS1 | 8 peptides; runs 0 / 16 / 0 | 9 peptides, now together with NEP; runs 0 / 16 / 1 |
| PB1 | **not reported** | 6 peptides; runs **6 / 11 / 10** |
| PB2, PA, PA-X, NA, M2 | not reported | not reported |

With the DPR sequences, the search accepts 10 viral peptides that the standard search did not, and loses one. Five of the ten are detected in mock or huH1N1 runs, where no swH1N1 protein is expected. In those runs, viral peptides are now detected 24 times (counting each peptide in each run), 22 of them by the newly accepted peptides; the standard search had 3 such detections. All six PB1 peptides are new. The most frequent, `WELMDDDYR`, is detected in 6 mock, 8 swH1N1 and 8 huH1N1 runs; each of the other five is detected in at most four runs. A peptide found as often in uninfected as in infected animals is not viral protein.

Adding a few thousand sequences thus changes which ordinary viral peptides MaxQuant accepts, not only how it groups them. **This search should be used for the DPR question only; viral protein results should come from the standard search.**

## 8. How far does the result go?

- **The filters were not decisive.** The single candidate fails the first biological check (Section 5), so the result does not depend on how strict the later filters are.
- **No evidence for DPRs is not evidence of their absence.** The ordinary viral proteins are barely detected (Section 6), and DPRs are expected far below them. The data are compatible with DPRs being present below the detection limit.
- **Modified DPR peptides could not be found.** The library contained no modified peptides (Section 2, point 4), so a DPR peptide that is, for example, oxidised in the sample would have been missed. This is minor compared with the sensitivity limit.
- **The negative controls cover chance and host-derived false matches only.** Matches that require swH1N1 protein, such as modified viral peptides matched to a similar DPR sequence, would occur in swH1N1 pigs only. With no candidate left, this does not affect the present result.

## 9. Proposed next steps

1. **No further DPR analysis of this dataset seems worthwhile.** The pooled samples of the study (used by the authors to build their library) are mixtures that include mock tissue. They dilute the viral signal rather than concentrate it.
2. **To look for DPRs in infected animals, a targeted measurement is the better tool.** Junction peptides predicted from DelVG sequencing of the same samples can be measured by PRM (parallel reaction monitoring), ideally with synthetic, isotope-labelled peptides as standards. This is considerably more sensitive than the discovery measurement analysed here. Samples with more viral protein (for example, samples taken where and when viral load peaks) would help further.
3. **For future DIA searches with DPR sequences:**
   - Add a negative-control database, for example shuffled DPR sequences (an *entrapment* search). It would estimate the false-match rate within the DPR class, since MaxDIA does not report decoys.
   - Check whether the library can include modified peptides.

---

## Glossary

| Term | Meaning |
|---|---|
| DDA (data-dependent acquisition) | measurement mode in which the instrument isolates and fragments one peptide at a time; each identification rests on its own spectrum (Bergant data) |
| DIA (data-independent acquisition) | measurement mode in which the instrument fragments all peptides within a wide mass window together; spectra are mixtures (Laybourn data) |
| Decoy | a reversed protein sequence added to the search as a negative control; every decoy match is false |
| Deamidation | chemical change of N to D or Q to E during sample preparation; the product is identical to an encoded D or E |
| Entrapment search | a search with added sequences known to be absent from the sample (for example shuffled ones); their matches estimate the false-match rate |
| FDR (false discovery rate) | the expected share of false identifications in an accepted list; the standard is 1 % |
| Fragment | a piece of a peptide after it is broken apart in the instrument; the fragments' masses reveal the sequence |
| Library | the list of peptides, with their expected fragments and retention times, that a DIA search looks for; here predicted from the protein sequences |
| Negative control | a sample in which the sought signal cannot be genuine (here: uninfected pigs, and huH1N1-infected pigs for swH1N1-derived sequences) |
| PEP (posterior error probability) | estimated probability that one specific identification is wrong |
| PRM (parallel reaction monitoring) | a targeted measurement of a few chosen peptides; more sensitive than discovery measurements |
| Protein group | proteins that MaxQuant cannot distinguish with the peptides found and therefore reports together |
| q-value | the lowest error rate (FDR) at which an identification would be accepted |
| Retention time | the time at which a peptide leaves the chromatography column; reproducible for a given peptide |
| Run | one measurement of one sample |
| Tryptic peptide | a peptide produced by the enzyme trypsin, ending in K or R |

## Files

- `answers.md` contains the complete, automatically generated results, including the filter rules, the search space and all viral peptides gained or lost relative to the standard search.
- `figures/` and `tables/` contain the figure and the per-peptide and per-run tables, written by the script and not kept in git.
- `scripts/dpr_evidence.py` is the analysis script. Its header documents all definitions.
