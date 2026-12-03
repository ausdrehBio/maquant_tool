# MaxQuant in this repository: workflow reference

This file describes how MaxQuant is run in this repository. Read it fully before processing a dataset.

## Overview

- MaxQuant 2.9.0 runs inside a local podman image, `localhost/maxquant:2.9.0`.
- Each dataset lives in its own folder under `projects/`.
- A MaxQuant run needs two input files besides the data: `mqpar.xml` (all analysis parameters) and `design.txt` (sample assignment of the raw files). Both live in the project's `parameter/` folder.
- Every project has a runner script, `run_<project_name>.sh`, which performs the MaxQuant run. **Full runs are only started through this script**, so every result in the repository is reproducible with one command.
- On a Linux server, `run_server.sh` in the project folder sets up everything on a fresh clone and then calls the runner script (section 8).
- If parameter files or the runner script are missing, create them as described below.
- **Never start a full MaxQuant run without the user's confirmation of the design and the key parameters.** A run takes from minutes to many hours, and a wrong parameter means repeating it.

## Repository layout

```
repo/
├── maxquant_intro.md
├── Dockerfile                     image definition (section 1)
├── .dockerignore
├── MaxQuant_v.2.9.0/              MaxQuant release (local only, not in git)
└── projects/
    └── <project_name>/
        ├── run_<project_name>.sh  runner script: reproduces the MaxQuant run
        ├── get_data_<project_name>.sh  optional: downloads public data (section 6)
        ├── data_manifest.tsv      optional: sizes and checksums of the downloaded files
        ├── make_parameters_<project_name>.sh  optional: creates parameter/ from a deposited mqpar.xml
        ├── run_server.sh          optional: server entry point (section 8)
        ├── setup.sh               optional: micromamba, conda environment, image (section 8)
        ├── environment.yml        optional: host tools for run_server.sh (section 8)
        ├── data/                  .raw files and FASTA file(s), input only
        ├── parameter/             mqpar.xml, design.txt
        ├── results/               MaxQuant output, run log, run info
        └── analysis_of_results/   downstream scripts, plots, tables
```

Roles of the folders:

| Folder | Content | Written by |
|---|---|---|
| `data/` | raw files, FASTA | the user. Raw and FASTA files are never modified. MaxQuant adds working files (per-raw-file folders, `.index` files, a copy of mqpar.xml, `combined/` during the run), the runner script adds `mqpar_run.xml` (section 5) |
| `parameter/` | `mqpar.xml`, `design.txt` | generated once, then edited only on purpose |
| `results/` | `combined/`, `maxquant_run.log`, `run_info.txt` | only the runner script |
| `analysis_of_results/` | QC, plots, statistics | analysis scripts, which read `results/` and never modify it (one exception: PTXQC, section 7) |

Reference project: `projects/tutorial_galaxy/` (Galaxy Training Network tutorial "Label-free data analysis using MaxQuant", two human serum samples).

---

## 1. The podman image

### Why a container

MaxQuant's GUI runs only on Windows. The command-line version runs on .NET 8, but on native macOS with Apple Silicon, Thermo's raw file reader (`ThermoFisher.CommonCore.RawFileReader.dll`) fails to load. Do not attempt native runs on the Mac. Inside a Linux x64 container, which is MaxQuant's officially supported platform, it works. .NET exists only inside the image, so the host needs podman but no .NET.

The container engine is podman, on the Mac and on servers. On a Linux x86_64 server, rootless podman runs the image natively. On the Mac, podman runs containers in a Linux VM, the podman machine, and emulates x64 there. Create the machine once with enough CPUs and memory, since MaxQuant needs about 3 GB per thread:

```bash
brew install podman
podman machine init --cpus 8 --memory 24576    # memory in MB
podman machine start
```

The project folders must be inside the home folder, which the machine mounts by default.

### Check that the image exists

```bash
podman image exists localhost/maxquant:2.9.0 && echo "image present"
```

Podman stores locally built images under the `localhost/` prefix. Scripts use the full name together with `--pull never`, so podman never looks for the image in a registry.

### Rebuild only if it is missing or out of date

Requires the unzipped release in `MaxQuant_v.2.9.0/` at the repository root. On a server, `setup.sh` builds the image, and rebuilds it when `Dockerfile` or `.dockerignore` changed (section 8). If `Dockerfile` or `.dockerignore` are missing at the root, create them with this content.

`Dockerfile`:

```dockerfile
FROM --platform=linux/amd64 mcr.microsoft.com/dotnet/runtime:8.0
# libgomp1 (OpenMP): needed by MaxQuant's libxgboost.so (MaxDIA library prediction) and
# libbaf2sql_c.so (Bruker raw files); the .NET base image lacks it
RUN apt-get update \
    && apt-get install -y --no-install-recommends libgomp1 \
    && rm -rf /var/lib/apt/lists/*
COPY MaxQuant_v.2.9.0 /opt/maxquant
WORKDIR /work
ENTRYPOINT ["dotnet", "/opt/maxquant/bin/MaxQuantCmd.dll"]
```

Images built before `libgomp1` was added run DDA searches of Thermo data normally, but MaxDIA with a predicted library fails at the job "DIA library preparation" (section 9). Rebuild them.

`.dockerignore` (keeps raw data out of the build; podman reads it like Docker):

```
projects/
.git/
```

```bash
podman build --platform linux/amd64 -t localhost/maxquant:2.9.0 .
podman run --rm --pull never --platform linux/amd64 --ulimit nofile=-1:-1 localhost/maxquant:2.9.0 --version   # expect: MaxQuantCmd 2.9.0.0 (on stderr)
```

The build pulls the .NET 8 base image from `mcr.microsoft.com` once and installs `libgomp1` from the Debian mirrors, so it needs internet access. `setup.sh` also adds the label `maxquant_tool.build_cksum` (a checksum of `Dockerfile` and `.dockerignore`), which tells it whether the image is current. An image built by hand without the label is rebuilt by `setup.sh` once.

Check that MaxQuant's native libraries find every library they need (`setup.sh` does the same and stops if one is missing). The command must print nothing:

```bash
podman run --rm --pull never --platform linux/amd64 --ulimit nofile=-1:-1 --entrypoint sh localhost/maxquant:2.9.0 \
  -c 'ldd /opt/maxquant/bin/*.so | grep "not found"'
```

---

## 2. How to run the container

### Mount convention

The **project folder** is mounted at `/work`. Every path MaxQuant sees must be a container path:

| On the host | In the container |
|---|---|
| `projects/<name>/data/` | `/work/data/` |
| `projects/<name>/parameter/` | `/work/parameter/` |
| `projects/<name>/results/` | `/work/results/` |

Host paths (`/Users/...`) inside `mqpar.xml` or in MaxQuant arguments will fail. Because all paths are relative to the project mount, a project folder stays valid when moved or copied.

### Base command for short tasks

For generating, editing and checking parameter files (sections 3 and 4). Run from the repository root; the later examples use this `mq` function:

```bash
P=projects/<project_name>
mq() { podman run --rm --pull never --platform linux/amd64 --security-opt label=disable \
         --ulimit nofile=-1:-1 -v "$(pwd)/$P":/work localhost/maxquant:2.9.0 "$@"; }
mq <MaxQuant arguments>
```

| Option | Why |
|---|---|
| `--pull never` | use the local image, never contact a registry |
| `--platform linux/amd64` | MaxQuant's platform; emulated on the Mac, native on x86_64 servers |
| `--security-opt label=disable` | on servers with SELinux, the mounted project folder is otherwise not accessible; no effect elsewhere |
| `--ulimit nofile=-1:-1` | open-files limit in the container: the highest the user may set (`-1` means the podman process's own maximum). A server's `containers.conf` can set a fixed higher default (`default_ulimits`), which rootless podman cannot apply: the container then fails with `crun: setrlimit RLIMIT_NOFILE: Operation not permitted`. On the Mac the limit stays the same. |

`ENTRYPOINT` already calls `MaxQuantCmd.dll`, so only MaxQuant's arguments follow the image name. All MaxQuant options: `mq --help`.

Rootless podman maps the container's root user to the user who starts it, so files MaxQuant writes belong to that user.

Full runs go through the runner script (section 5), not through ad hoc `podman run` calls.

---

## 3. mqpar.xml

### Purpose

`mqpar.xml` is MaxQuant's parameter file. It holds every setting of an analysis in one XML file: input files, FASTA databases, sample assignment, enzyme, modifications, mass tolerances, FDR thresholds, quantification method and output options. The command-line version takes its settings only from this file. The Windows GUI and the Galaxy MaxQuant tool also write an mqpar.xml before each run, so it is the common exchange format. MaxQuant copies it into its output, which makes it the record of how the data were processed.

### Properties

- Plain XML. Each tag is one parameter, for example `<maxMissedCleavages>2</maxMissedCleavages>`. Lists use `<string>` children.
- Contains absolute paths (FASTA and raw files). In this repository these must be `/work/...` paths.
- **Version-bound.** An mqpar.xml runs only with the MaxQuant version that created it. Check `<maxQuantVersion>`.
- Parameters inside `<parameterGroups>` apply per group of raw files. Normally all files share one group.
- The same modification names appear in several blocks (searched modifications, modifications used for quantification). Edit only the block you intend to change.

### Generate a new one

`design.txt` must exist first (section 4).

```bash
mq --create \
  --newMqpar /work/parameter/mqpar.xml \
  --LCMSType ST --instrumentType TO \
  --pathFasta /work/data/<database>.fasta \
  --pathRawFileFolder /work/data \
  --experimentalDesign /work/parameter/design.txt \
  --useLFQ \
  --numThreads 4
```

| Option | Meaning | Values |
|---|---|---|
| `--LCMSType` | acquisition and quantification type | `ST` standard DDA, `R2`/`R3` TMT reporter ions MS2/MS3, `DIA` MaxDIA, `TD` TIMS-DDA, more in `--help` |
| `--instrumentType` | sets instrument-specific defaults (mass tolerances, peak detection) | `TO` Orbitrap, `TA` Astral, `BT` Bruker TIMS, `BQ` Bruker Q-TOF, `SC` Sciex, `AQ` Agilent, `WQ` Waters |
| `--pathFasta` | one or several FASTA files, space-separated | |
| `--pathFastaFolder` | add all FASTA files in a folder | |
| `--pathRawFileFolder` | all raw files in this folder are included | |
| `--useLFQ` | label-free quantification (MaxLFQ) | |
| `--useMBR` | match between runs | |
| `--numThreads` | CPU threads, at or below `podman info --format '{{.Host.CPUs}}'`; the runner script can override it per run (`--threads`) | |

Full runs have been tested with this image for standard DDA on Thermo Orbitrap data. For DIA, see "DIA (MaxDIA)" below.

`--create` takes the raw files from `--pathRawFileFolder`, not from `design.txt`: a raw file missing from `design.txt` gets an empty experiment name without a warning, and a `design.txt` row without a raw file is dropped. `--create` and `--dryrun` do not open raw files (the FASTA files must exist), so parameters can be prepared against empty placeholder files named after `design.txt` before a download has finished. Example: `projects/Bergant_2023/make_parameters_Bergant_2023.sh`.

### Output location

The mqpar.xml of MaxQuant 2.9.0 has no parameter for the location of `combined/`. MaxQuant writes `combined/` into the raw file folder, `data/`, together with per-raw-file working folders and `.index` files next to the raw files. After a successful run, the runner script moves `data/combined/` to `results/combined/` (section 5).

### Default search parameters

These defaults suit standard bottom-up experiments. Keep them unless the user specifies otherwise.

| Parameter | Tag | Default |
|---|---|---|
| Enzyme | `<enzymes>` | Trypsin/P (cleaves after K/R, also before P) |
| Max. missed cleavages | `<maxMissedCleavages>` | 2 |
| Fixed modifications | `<fixedModifications>` | Carbamidomethyl (C) |
| Variable modifications | `<variableModifications>` | Oxidation (M), Acetyl (Protein N-term) |
| Min. peptide length | `<minPeptideLength>` | 7 |
| Min. unique peptides | `<minUniquePeptides>` | 0 |
| PSM and protein FDR | | 0.01 |
| Identifier parse rule | `<identifierParseRule>` | UniProt accession, regex below |
| Description parse rule | `<descriptionParseRule>` | `>(.*)` |

Default identifier parse rule, as it appears in mqpar.xml:

```xml
<identifierParseRule>>[^|]*\|(.*?)\|</identifierParseRule>
```

It takes the accession between the first two `|` of a UniProt header (`>sp|P02768|ALBU_HUMAN ...` gives `P02768`). If FASTA headers are not in UniProt format, the rule must be adapted, otherwise protein IDs are wrong.

The `tutorial_galaxy` project deviates from these defaults on purpose to reproduce the tutorial (1 missed cleavage, no variable modifications, min. 1 unique peptide, description rule `>(.*) OS`, LFQ min. ratio count 2 instead of the `--create` default 1). Do not copy these settings to other projects.

### Editing

Single values:

```bash
mq --changeParameter /work/parameter/mqpar.xml numThreads 8
```

Use the full parameter name. `--changeParameter` matches partial names, and if a name matches several parameters it asks interactively, which a plain `podman run` (without `-it`) cannot answer.

Direct edits with `sed` (macOS syntax `-i ''`). Always back up first and diff afterwards:

```bash
cp $P/parameter/mqpar.xml $P/parameter/mqpar_default.xml
sed -i '' 's|<maxMissedCleavages>2</maxMissedCleavages>|<maxMissedCleavages>1</maxMissedCleavages>|' $P/parameter/mqpar.xml
diff $P/parameter/mqpar_default.xml $P/parameter/mqpar.xml
```

Removing entries from one list block only:

```bash
sed -i '' -e '/<variableModifications>/,/<\/variableModifications>/{' -e '/<string>/d' -e '}' $P/parameter/mqpar.xml
```

### Reusing an existing mqpar.xml

1. Check `<maxQuantVersion>`. It must be 2.9.0.x for this image. Otherwise generate a new file and transfer the non-default settings. Example: `projects/Bergant_2023/` (authors' mqpar.xml of MaxQuant 1.5.6.2, transferred by `make_parameters_Bergant_2023.sh`).
2. Check that all paths are `/work/...` paths and point to existing files.
3. Check that `<filePaths>` lists exactly the raw files of this dataset and `<experiments>` the intended sample names, in the same order.
4. To update FASTA and raw paths in one step (arguments: new file, FASTA folder, raw folder):

```bash
mq /work/parameter/mqpar_template.xml --changeFolder /work/parameter/mqpar.xml /work/data /work/data
```

If the number or names of raw files changed, regenerating the file with a new `design.txt` is less error-prone than editing `<filePaths>` and `<experiments>` by hand.

### Verify

```bash
grep -n -A3 -E "<maxQuantVersion>|<fastaFilePath>|<filePaths>|<experiments>" $P/parameter/mqpar.xml
mq /work/parameter/mqpar.xml --dryrun
```

`--dryrun` parses the file and prints the job list without processing. A malformed file fails here within seconds. The runner script repeats this check before every run, and before it checks that every raw, FASTA and DIA library path in mqpar.xml exists.

### Own FASTA files

Sequences that no public database provides (variants, constructs, a project-specific protein list) go into an own FASTA file, which MaxQuant searches together with the others. Examples: `projects/Bergant_2023_adapted/` (DDA) and `projects/Laybourn_2024_adapted/` (DIA: MaxDIA predicts its library from all FASTA files of the search, so the own file needs no further setting).

- Keep it in the project's `parameter/` folder, so it is in git: `data/` is not. List it in `mqpar.xml` as a further `<FastaFileInfo>` with the path `/work/parameter/<name>.fasta` and the parse rules of the other files, apart from the identifier rule where its headers need another one.
- Header and identifier rule, one of two forms:
  - UniProt form `>db|ID|ENTRY description`, for example `>sp|P42212|GFP_AEQVI Green fluorescent protein OS=Aequorea victoria OX=6100 GN=GFP`, with the default rule `>[^|]*\|(.*?)\|`: the text between the first two `|` is the ID.
  - Any `>ID description`, for example `>PR8_3frame_uniq_000001 len=752`, with the rule `>([^\s]*)` in this file's `<FastaFileInfo>`: the first word is the ID. Without it, MaxQuant finds no ID in such headers.
- IDs must be unique, in the file and across all FASTA files of the search, must not start with `CON__` or `REV__`, and must not contain `;` (MaxQuant's separator). The sequence lines contain only one-letter amino-acid codes; the line length does not matter.
- The runner records the file's checksum in `results/run_info.txt` and refuses to continue an unfinished run after it changed.

### DIA (MaxDIA)

Example: `projects/Laybourn_2024/` (Orbitrap Exploris 480, FAIMS at one compensation voltage) and its variants `Laybourn_2024_depositedfasta`, `_pools`, `_poollib` and `_adapted` (one more FASTA file).

- Run type `--LCMSType DIA`. `FDIA` (FAIMS-MaxDIA) has no label-free quantification in 2.9.0: with `--useLFQ` the dry run stops with `We do not support FAIMS DIA LFQ`. Data with a single FAIMS compensation voltage need no FAIMS run type, since MaxQuant sets FAIMS only for more than one CV (changelog 2.8.1).
- The spectral library is set by `--libraryType` in `--create`, which writes `<diaLibraryType>` in mqpar.xml:

| `--libraryType` | `<diaLibraryType>` | Library | Files in mqpar.xml |
|---|---|---|---|
| `OTF` (default) | 0 | predicted on the fly from the FASTA files | none |
| `DDA` | 2 | results of a MaxQuant search, DDA or DIA ("Library generation from DIA samples", changelog 2.3.0.0) | `evidence.txt` in `<diaEvidencePaths>`, `msms.txt` in `<diaMsmsPaths>` |
| `PR`, `TSV` | not used here | a predicted `library.txt` of an earlier run; a tab-separated library | `<diaLibraryPaths>` |

- `--create --pathLibrary evidence.txt msms.txt` writes both files into both lists. Write one file per list instead (example: `make_parameters_Laybourn_2024_poollib.py`).
- Library files must lie in the project folder, like everything MaxQuant reads. The runner treats them like FASTA files: it checks that they exist, records their SHA-256 in `run_info.txt`, compares them before continuing a run, and copies them with `--workdir`.
- DIA parameters with their own tags: `<maxMissedCleavagesDia>` (default 1; the missed cleavages of the library, which `<maxMissedCleavages>` does not set), `<diaMaxModifications>` (default 2 variable modifications per library peptide), `<diaMinCharge>` and `<diaMaxCharge>` (1 and 4), `<lfqMinRatioCountDia>` (2). Match between runs does not apply.
- A predicted library adds five jobs ("DIA library preparation" to "Sort library 0"): 50 jobs instead of 45.
- A library predicted from the FASTA files (`OTF`) holds unmodified peptides only. None of the Laybourn searches contains a modified peptide (`modificationSpecificPeptides.txt`), although `<variableModifications>` and `<diaMaxModifications>` are set; a library built from such a search (`DDA` type, Laybourn_2024_poollib) inherits this. The variable modifications in mqpar.xml therefore do not show what such a search covers; check the output.
- Status: full runs of Laybourn_2024 and its variants completed on a Linux x86_64 server. The predicted library needs `libgomp1` in the image (section 1): without it, the first server run of Laybourn_2024_pools stopped at "DIA library preparation". The runner limits OpenMP to one thread per MaxQuant process (section 5, notes on the template); without the limit, the next attempt stopped at "Library prediction 0". On the Mac, the x64 emulation (qemu in the podman machine) cannot read the Laybourn_2024 raw files: MaxQuant stops at once with `AccessViolationException` in `ThermoFisher.CommonCore.RawFileReader ... ScanEvent.CompareTo`, with one thread as well, and leaves a `qemu_dotnet_*.core` file of several hundred MB in the project folder. The Q Exactive DDA files of Bergant_2023 are read there without problems. Run such data on a Linux x86_64 server; `--create` and `--dryrun` work on the Mac.
- `--create` in the DIA modes failed now and then on the Mac with `Error creating mqpar.xml: Exception has been thrown by the target of an invocation` and a truncated file; the same call then worked. `make_parameters_Laybourn_2024.sh` repeats it up to 3 times.

---

## 4. design.txt

### Purpose

The experimental design file assigns raw files to samples ("experiments"). MaxQuant treats raw files and samples separately because one sample can span several raw files, for example after fractionation. Each experiment name becomes its own intensity column in the output tables (`Intensity <name>`, `LFQ intensity <name>`). Without a correct assignment, raw files can end up pooled into one column, and per-sample quantification is lost.

### Format

Tab-separated, with a header row and one row per raw file:

| Column | Content |
|---|---|
| `Name` | raw file name without `.raw`, exactly as on disk |
| `Fraction` | fraction number, empty if not fractionated |
| `Experiment` | sample name, becomes the output column name |
| `PTM` | `True` for PTM-enriched runs (for example phosphopeptide enrichment), otherwise `False` |

Unfractionated example:

```
Name	Fraction	Experiment	PTM
sample1		control_1	False
sample2		treated_1	False
```

Fractionated example (one sample measured as three raw files):

```
Name	Fraction	Experiment	PTM
s1_f01	1	sample1	False
s1_f02	2	sample1	False
s1_f03	3	sample1	False
```

### Properties and pitfalls

- **Real tabs are required.** Write the file with `printf` and check with `cat -t` (tabs appear as `^I`):

```bash
printf 'Name\tFraction\tExperiment\tPTM\nsample1\t\tsample1\tFalse\n' > $P/parameter/design.txt
cat -t $P/parameter/design.txt
```

- Contains no paths, so it needs no changes for the container.
- Experiment names should be short and without spaces. They become column headers.
- Every raw file in `data/` must appear in the file.

---

## 5. The runner script

### Purpose

`run_<project_name>.sh` is the single, documented way to run MaxQuant for a project. It fixes everything that is not stored in `mqpar.xml`: which image is used, how the project is mounted, where output goes, how earlier results are handled, and what is logged. Together with `data/` and `parameter/`, it makes a result reproducible with one command: anyone with the image can rerun the project and get the same output.

### What it does

1. Checks prerequisites: podman available, image present, `mqpar.xml` and `design.txt` present, every raw, FASTA and DIA library path in `mqpar.xml` is a `/work/...` path to an existing file.
2. Handles earlier results:
   - A finished run (`results/combined/`) is never overwritten without `--clean`.
   - An unfinished run (`data/combined/` left by a failure, a stop or a SLURM time limit) is continued if `mqpar.xml`, `design.txt` and the FASTA and DIA library files listed in `mqpar.xml` have the checksums recorded in `results/run_info.txt`. If one of them changed, it stops and asks for `--clean`. MaxQuant restarts with `--partial-processing` (job numbers from `results/dryrun.txt`):
     - after a stop, at the job after the last finished one (`data/combined/proc/#runningTimes.txt`);
     - after a failure, at the failed job, which `proc/` marks with `<job> <n>.error.txt`. MaxQuant lists a failed job in `#runningTimes.txt` like a finished one, so this check comes first. Proc file names differ from the job names (`MSMS_main_search` for "MS/MS main search"), so names are compared without spaces and punctuation.

     Markers and error files of the interrupted job are removed before the restart. The error itself stays in `results/maxquant_run.log`.
   - `--clean` deletes `results/combined/` and MaxQuant's working files in `data/` (per-raw-file folders, `.index` files, the mqpar copies). It never touches raw or FASTA files.
3. Checks free disk space: MaxQuant's working files and `combined/` need up to 2.2 times the size of the raw files, minus what a continued run has already written. With less free space it stops, unless called with `--skip-disk-check`. A run that fills the disk fails hours in. With `--workdir`, the check applies to the work folder and adds the input files still to be copied, which are then copied.
4. Writes `data/mqpar_run.xml`, a copy of `mqpar.xml` with this run's thread count: `--threads N`, otherwise the CPUs of the SLURM job (`SLURM_CPUS_PER_TASK`), otherwise `numThreads` from `mqpar.xml`. The thread count changes only the speed, not the results. A new run then checks the parameters with `--dryrun`.
5. Writes `results/run_info.txt`: date, image ID, MaxQuant version, threads, SHA-256 checksums of `mqpar.xml`, `design.txt`, the raw files and the FASTA and DIA library files listed in `mqpar.xml`, wherever they are in the project. The checksums prove which exact inputs produced the results. A continued run appends one line. With `--workdir`, the checksums are those of the copies MaxQuant read, and a line `inputs: copies in a work folder (--workdir)` says so.
6. Runs MaxQuant in the container and writes the full log to `results/maxquant_run.log` (appended when continued).
7. Moves `combined/` from `data/` to `results/` (MaxQuant 2.9.0 always writes it into `data/`). With `--workdir`, it copies `combined/` to `results/` and then deletes the work folder.

It does not run downstream analysis. QC and statistics belong in `analysis_of_results/`.

With `--workdir DIR`, MaxQuant runs on copies of the input files in a folder of its own, `DIR/maxquant_<uid>_<project_name>/`, for example on a compute node's local disk when the project folder is on slow storage (section 8, batch jobs). That folder is mounted at `/work` instead of the project folder:
- The runner copies the raw, FASTA and DIA library files listed in `mqpar.xml` there. A copy with the size of the original counts as done, so a rerun copies only what is missing.
- MaxQuant writes its working files and `combined/` there. `results/`, with the log, `run_info.txt` and `dryrun.txt`, stays in the project folder.
- An unfinished run can only be continued where its work folder is: on the same node, with the same `--workdir`. Anywhere else the runner starts a new run.
- An unfinished run in the project folder's `data/combined/` blocks `--workdir`. Continue it without `--workdir`, or delete it with `--clean`.

### Rules

- One runner script per project, at the project root.
- The script determines its own location, so it works from any working directory.
- No project-specific settings in the script beyond what is listed in its header. Analysis settings belong in `mqpar.xml`.
- Change the script only when the run procedure changes, not for parameter changes.
- Never edit or overwrite a runner script while it runs. Bash reads a script while executing it and, after MaxQuant finishes, continues at the old byte position in the changed file: the final step (moving `combined/` to `results/`) is then lost or replaced by other commands. Before changing a runner, check that no run of that project is active: `pgrep -fl run_<project_name>.sh` and `podman ps --filter name=mq_<project_name>`.

### Usage

```bash
projects/<project_name>/run_<project_name>.sh                     # first run, or continue an unfinished one
projects/<project_name>/run_<project_name>.sh --clean             # rerun from job 1, deletes previous results
projects/<project_name>/run_<project_name>.sh --threads 16        # thread count for this run
projects/<project_name>/run_<project_name>.sh --skip-disk-check   # start despite the disk space check
projects/<project_name>/run_<project_name>.sh --workdir /tmp      # run on copies in a local folder (servers)
```

`CLEAN=1` and `SKIP_DISK_CHECK=1` work like `--clean` and `--skip-disk-check`.

Long runs: start in the background and follow the log. On the Mac, `caffeinate -i` keeps it awake while the runner runs:

```bash
P=projects/<project_name>
mkdir -p $P/results
nohup caffeinate -i $P/run_<project_name>.sh > $P/results/nohup.out 2>&1 &
tail -f $P/results/maxquant_run.log
podman ps --filter name=mq_<project_name>                    # still running?
```

`nohup.out` holds the runner's own messages. If a check fails before MaxQuant starts (steps 1 to 4), the error appears only there, and `maxquant_run.log` is not written.

A finished run ends with `Finish writing tables` in the log. On failure, the log names a job. Details are in `combined/proc/<job>.error.txt`: under `data/` if the script stopped before moving `combined/`, otherwise under `results/`.

To stop a run: `podman stop mq_<project_name>`. To continue it later, start the runner again without `--clean`. Closing the Mac's lid pauses a run, which then continues after waking.

### Template

For a new project, copy this file to `projects/<project_name>/run_<project_name>.sh` and make it executable with `chmod +x`. Nothing needs to be edited unless the image tag changes.

```bash
#!/usr/bin/env bash
# Reproducible MaxQuant run for one project, in podman.
# Usage:  ./run_<project>.sh [--clean] [--threads N] [--skip-disk-check] [--workdir DIR]
#   no option          first run; continues an unfinished run (crash, stop, SLURM time limit)
#                      if parameter/mqpar.xml and design.txt are unchanged
#   --clean            deletes previous results and MaxQuant working files, starts at job 1
#   --threads N        MaxQuant threads (default: $SLURM_CPUS_PER_TASK, else numThreads in mqpar.xml)
#   --skip-disk-check  starts despite too little free disk space
#   --workdir DIR      runs MaxQuant on copies of the input files in DIR, for example on a compute
#                      node's local disk when the project folder is on slow storage; combined/ is
#                      copied to results/, and the copies are deleted after a finished run
#   CLEAN=1 and SKIP_DISK_CHECK=1 work like --clean and --skip-disk-check.
# Details: maxquant_intro.md, section 5
set -euo pipefail

IMAGE="localhost/maxquant:2.9.0"
PROJECT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_NAME="$(basename "$PROJECT_DIR")"
CONTAINER="mq_${PROJECT_NAME}"
MQPAR_HOST="$PROJECT_DIR/parameter/mqpar.xml"
MQPAR_RUN="/work/data/mqpar_run.xml"            # mqpar.xml with this run's thread count
RESULTS="$PROJECT_DIR/results"
LOG="$RESULTS/maxquant_run.log"
OMP="OMP_THREAD_LIMIT=1"                        # OpenMP threads per MaxQuant process, see mq()

cd "$PROJECT_DIR"
fail() { echo "ERROR: $*" >&2; exit 1; }
# $work is the folder mounted as /work: the project folder, or its copy with --workdir.
# --ulimit nofile=-1:-1: open-files limit as high as this process may set it; a fixed
# default_ulimits in a server's containers.conf can exceed that, and the container fails to start
# -e "$OMP": MaxQuant runs up to --threads processes at a time; without the limit, the OpenMP
# library in each (libgomp, used by XGBoost in MaxDIA) can start one thread per CPU of the host,
# more than a large server allows a container ("libgomp: Thread creation failed")
mq() { podman run --rm --pull never --platform linux/amd64 --security-opt label=disable \
         --ulimit nofile=-1:-1 -e "$OMP" -v "$work":/work "$IMAGE" "$@"; }
sha256() { if command -v sha256sum > /dev/null; then sha256sum "$@"; else shasum -a 256 "$@"; fi; }
# true if file $2 exists and has the size of file $1
same_size() { [[ -f "$2" && "$(wc -c < "$1" | tr -d ' ')" == "$(wc -c < "$2" | tr -d ' ')" ]]; }
# MaxQuant's working files in a data folder: combined/, a folder and an .index file per raw
# file, the mqpar copies. Raw, FASTA and library files stay.
remove_working_files() {
  local d="$1" raw
  rm -rf "$d/combined"
  for raw in "$d"/*.raw; do
    [[ -e "$raw" ]] || continue
    rm -rf "${raw%.raw}"
    rm -f "${raw%.raw}.index"
  done
  rm -f "$d/mqpar.xml" "$d/mqpar_run.xml"
}
# id of a job in results/dryrun.txt; names are compared without spaces and punctuation, since
# MaxQuant's proc files write "MS/MS main search" as MSMS_main_search. Only lines with a numeric
# id count: the header and podman warnings (servers without a login session) are skipped.
job_id() {
  awk -F'\t' -v n="$1" 'function norm(s) { gsub(/[^A-Za-z0-9]/, "", s); return s }
    $1 ~ /^[0-9]+$/ && norm($2) == norm(n) { hits++; id = $1 } END { if (hits == 1) print id }' results/dryrun.txt
}

clean="${CLEAN:-0}"
skip_disk="${SKIP_DISK_CHECK:-0}"
threads="${SLURM_CPUS_PER_TASK:-}"
workdir=""
while (( $# > 0 )); do
  case "$1" in
    --clean) clean=1 ;;
    --skip-disk-check) skip_disk=1 ;;
    --threads)
      [[ "${2:-}" =~ ^[1-9][0-9]*$ ]] || fail "--threads needs a positive number"
      threads="$2"
      shift ;;
    --workdir)
      [[ -n "${2:-}" ]] || fail "--workdir needs a folder"
      workdir="$2"
      shift ;;
    *) fail "unknown option: $1 (usage at the top of run_$PROJECT_NAME.sh)" ;;
  esac
  shift
done

# the folder mounted as /work. With --workdir, a folder of its own in DIR holds copies of the
# raw, FASTA and library files and all of MaxQuant's working files; results/ stays in the
# project folder.
work="$PROJECT_DIR"
copy_mode=0
if [[ -n "$workdir" ]]; then
  [[ -d "$workdir" && -w "$workdir" ]] || fail "--workdir $workdir is not a writable folder"
  work_name="maxquant_$(id -u)_$PROJECT_NAME"
  work="$(cd "$workdir" && pwd)/$work_name"
  copy_mode=1
  echo "work folder: $work_name in $workdir on $(uname -n)"
fi
FINISHED="$work/data/combined/proc/#runningTimes.txt"  # MaxQuant's list of finished jobs
continue_hint="run this script again to continue"
if (( copy_mode )); then
  continue_hint="run this script again with --workdir $workdir on $(uname -n) to continue"
fi

# 1. prerequisites
command -v podman > /dev/null || fail "podman not found"
podman image exists "$IMAGE" || fail "image $IMAGE missing, see maxquant_intro.md section 1"
[[ -f parameter/mqpar.xml ]] || fail "parameter/mqpar.xml missing"
[[ -f parameter/design.txt ]] || fail "parameter/design.txt missing"
compgen -G "data/*.raw" > /dev/null || fail "no .raw files in data/"
# paths of the DIA library files in mqpar.xml (MaxDIA with a library from files, e.g. evidence.txt
# and msms.txt of an earlier search); none for DDA and for libraries predicted on the fly
lib_paths() {
  local t
  for t in diaLibraryPaths diaEvidencePaths diaMsmsPaths; do
    sed -n "/<$t>/,/<\/$t>/s|.*<string>\(.*\)</string>.*|\1|p" "$MQPAR_HOST"
  done
}
# raw, FASTA and library paths in mqpar.xml must be container paths to existing files
mq_paths="$({ sed -n -e 's|.*<fastaFilePath>\(.*\)</fastaFilePath>.*|\1|p' \
  -e '/<filePaths>/,/<\/filePaths>/s|.*<string>\(.*\)</string>.*|\1|p' "$MQPAR_HOST"; lib_paths; } \
  | awk 'NF && !seen[$0]++')"
[[ -n "$mq_paths" ]] || fail "no raw or FASTA paths found in mqpar.xml"
while IFS= read -r p; do
  [[ "$p" == /work/* ]] || fail "mqpar.xml path is not a /work/... path: $p"
  [[ -f "$PROJECT_DIR/${p#/work/}" ]] || fail "mqpar.xml path does not exist in the project: $p"
done <<< "$mq_paths"
# the FASTA and library files of the search, relative to the project folder (data/ or elsewhere,
# for example an own database in parameter/); their checksums go into results/run_info.txt
db_files="$({ sed -n 's|.*<fastaFilePath>\(.*\)</fastaFilePath>.*|\1|p' "$MQPAR_HOST"
  lib_paths; } | awk 'NF && !seen[$0]++ { sub(/^\/work\//, ""); print }')"
mqpar_threads="$(sed -n 's|.*<numThreads>\([0-9]*\)</numThreads>.*|\1|p' "$MQPAR_HOST")"
[[ "$mqpar_threads" =~ ^[0-9]+$ ]] || fail "mqpar.xml needs exactly one <numThreads>"
threads="${threads:-$mqpar_threads}"

# 2. previous results: --clean deletes them, an unfinished run with unchanged parameters continues
# a manual --dryrun leaves an empty data/combined/proc; rmdir removes only empty folders
for d in "$PROJECT_DIR" "$work"; do
  rmdir "$d/data/combined/proc" "$d/data/combined" 2>/dev/null || true
done
resume=""   # job id to continue at; empty for a new run
if [[ "$clean" == "1" ]]; then
  if [[ -d results/combined || -d data/combined || -d "$work/data/combined" ]]; then
    echo "--clean: removing previous results and MaxQuant working files"
    rm -rf results/combined results/combined.part
    remove_working_files data
    if (( copy_mode )); then remove_working_files "$work/data"; fi
  fi
elif [[ -d results/combined ]]; then
  fail "a finished run exists in results/combined; rerun with --clean to delete it and start again"
elif (( copy_mode )) && [[ -d data/combined ]]; then
  fail "data/combined in the project folder holds an unfinished run; continue it without --workdir, or rerun with --clean to delete it"
elif [[ -d "$work/data/combined" ]]; then
  while IFS= read -r f; do
    [[ -n "$f" ]] || continue
    recorded="$(awk -v f="$f" '$2 == f { print $1 }' results/run_info.txt 2>/dev/null || true)"
    [[ -n "$recorded" && "$(sha256 "$f" | cut -d' ' -f1)" == "$recorded" ]] \
      || fail "data/combined holds an unfinished run, but $f differs from results/run_info.txt; rerun with --clean"
  done <<< "$(printf '%s\n' parameter/mqpar.xml parameter/design.txt "$db_files")"
  [[ -f results/dryrun.txt ]] || fail "data/combined holds an unfinished run without results/dryrun.txt; rerun with --clean"
  last=""
  if [[ -f "$FINISHED" ]]; then
    last="$(tail -n +2 "$FINISHED" | tr -d '\r' \
      | awk -F'\t' 'NF { name = $1 } END { sub(/ +$/, "", name); print name }')"
  fi
  # a failed job leaves "<job> <n>.error.txt" in proc and is listed as finished all the same
  failed=""
  if [[ -d "$work/data/combined/proc" ]]; then
    failed="$(find "$work/data/combined/proc" -maxdepth 1 -name '*.error.txt' \
      | sed -e 's|.*/||' -e 's/ [0-9]*\.error\.txt$//' | head -1 || true)"
  fi
  if [[ -n "$failed" ]]; then
    resume="$(job_id "$failed")"
    [[ -n "$resume" ]] || fail "failed job \"$failed\" not found in results/dryrun.txt; rerun with --clean"
    echo "unfinished run: job $resume ($failed) had failed and is repeated, error in results/maxquant_run.log"
  elif [[ -z "$last" ]]; then
    resume=1
    echo "unfinished run: no job had finished, starting at job 1"
  else
    id="$(job_id "$last")"
    [[ -n "$id" ]] || fail "last finished job \"$last\" not found in results/dryrun.txt; rerun with --clean"
    resume=$(( id + 1 ))
    echo "unfinished run: continuing at job $resume (last finished: $last)"
  fi
  # markers and error files of the interrupted job; MaxQuant writes new ones
  if [[ -d "$work/data/combined/proc" ]]; then
    find "$work/data/combined/proc" -maxdepth 1 -type f ! -name '#runningTimes.txt' -delete
  fi
elif (( copy_mode )) && [[ -f results/run_info.txt ]]; then
  # a run interrupted on another node left its work folder there
  echo "no unfinished run in the work folder on $(uname -n); starting a new run"
fi
mkdir -p "$RESULTS"

# 3. disk space: MaxQuant's working files and combined/ need up to 2.2 times the raw data; with
# --workdir, the work folder also needs room for the input files not yet copied there
raw_kb="$(du -ck data/*.raw | tail -1 | cut -f1)"
used_kb=0
if [[ -n "$resume" ]]; then
  used_kb="$(du -sk "$work/data/combined" | cut -f1)"
  for raw in "$work"/data/*.raw; do
    for w in "${raw%.raw}" "${raw%.raw}.index"; do
      if [[ -e "$w" ]]; then used_kb=$(( used_kb + $(du -sk "$w" | cut -f1) )); fi
    done
  done
fi
need_kb=$(( raw_kb * 22 / 10 - used_kb ))
if (( need_kb < 0 )); then need_kb=0; fi
copy_kb=0
if (( copy_mode )); then
  while IFS= read -r p; do
    if ! same_size "$PROJECT_DIR/${p#/work/}" "$work/${p#/work/}"; then
      copy_kb=$(( copy_kb + $(du -k "$PROJECT_DIR/${p#/work/}" | cut -f1) ))
    fi
  done <<< "$mq_paths"
  need_kb=$(( need_kb + copy_kb ))
  mkdir -p "$work/data"
fi
free_kb="$(df -Pk "$work/data" | awk 'NR == 2 { print $4 }')"
disk="$(awk -v n="$need_kb" -v r="$raw_kb" -v u="$used_kb" -v c="$copy_kb" -v f="$free_kb" \
  -v w="$copy_mode" 'BEGIN {
  printf "about %.1f GB needed (2.2 x %.1f GB raw data", n / 1e6, r / 1e6
  if (u > 0) printf " minus %.1f GB already written", u / 1e6
  if (c > 0) printf " plus %.1f GB of input files to copy", c / 1e6
  printf "), %.1f GB free%s", f / 1e6, (w ? " in the work folder" : "") }')"
if (( free_kb < need_kb )); then
  [[ "$skip_disk" == "1" ]] \
    || fail "not enough disk space: $disk; free space, or rerun with --skip-disk-check"
  echo "WARNING: not enough disk space: $disk; --skip-disk-check, starting anyway"
else
  echo "disk space: $disk"
fi
# copies of the raw, FASTA and library files listed in mqpar.xml; a copy with the size of the
# original counts as done, an interrupted one (.part) is replaced
if (( copy_kb > 0 )); then
  echo "copying $(awk -v c="$copy_kb" 'BEGIN { printf "%.1f", c / 1e6 }') GB of input files to the work folder ..."
  start=$SECONDS
  while IFS= read -r p; do
    src="$PROJECT_DIR/${p#/work/}"
    dst="$work/${p#/work/}"
    if same_size "$src" "$dst"; then continue; fi
    mkdir -p "$(dirname "$dst")"
    cp "$src" "$dst.part" || fail "copying ${p#/work/} to the work folder failed"
    mv "$dst.part" "$dst"
  done <<< "$mq_paths"
  echo "copied in $(( (SECONDS - start) / 60 )) min"
fi

# 4. this run's copy of mqpar.xml, and the parameter check (new runs only)
sed "s|<numThreads>[0-9]*</numThreads>|<numThreads>$threads</numThreads>|" parameter/mqpar.xml \
  > "$work/data/mqpar_run.xml"
echo "threads: $threads"
if [[ -z "$resume" ]]; then
  echo "dry run ..."
  mq "$MQPAR_RUN" --dryrun > "$RESULTS/dryrun.txt" 2>&1 || fail "dry run failed, see results/dryrun.txt"
fi
n_jobs="$(awk -F'\t' 'NR > 1 && $1 ~ /^[0-9]+$/' "$RESULTS/dryrun.txt" | wc -l | tr -d ' ')"

# 5. run info: written by a new run, extended by a continued one; with --workdir, the
# checksums are those of the copies MaxQuant read
if [[ -z "$resume" ]]; then
  {
    echo "project:       $PROJECT_NAME"
    echo "date (UTC):    $(date -u +%Y-%m-%dT%H:%M:%SZ)"
    echo "image:         $IMAGE"
    echo "image id:      $(podman image inspect --format '{{.Id}}' "$IMAGE")"
    echo "maxquant:      $(mq --version 2>&1 | grep -m1 '^MaxQuantCmd')"
    echo "host:          $(uname -sm)"
    echo "threads:       $threads"
    echo "openmp:        $OMP"
    if (( copy_mode )); then echo "inputs:        copies in a work folder (--workdir)"; fi
    echo
    echo "sha256 of inputs:"
    sha256 parameter/mqpar.xml parameter/design.txt
    (
      cd "$work"
      sha256 data/*.raw
      while IFS= read -r db; do
        if [[ -n "$db" && -f "$db" ]]; then sha256 "$db"; fi
      done <<< "$db_files"
    )
  } > "$RESULTS/run_info.txt" || true
else
  {
    echo
    echo "continued (UTC): $(date -u +%Y-%m-%dT%H:%M:%SZ) at job $resume of $n_jobs," \
      "threads $threads, $OMP, host $(uname -sm), image id $(podman image inspect --format '{{.Id}}' "$IMAGE")"
  } >> "$RESULTS/run_info.txt" || true
fi

# 6. MaxQuant; a container left over from an interrupted run would block the name
if [[ -n "$resume" ]] && (( resume > n_jobs )); then
  echo "all $n_jobs MaxQuant jobs had finished"
else
  if podman container exists "$CONTAINER"; then
    [[ "$(podman container inspect --format '{{.State.Running}}' "$CONTAINER")" != "true" ]] \
      || fail "container $CONTAINER is running already, see podman ps"
    podman rm -f "$CONTAINER" > /dev/null
  fi
  if [[ -z "$resume" ]]; then
    : > "$LOG"
    echo "MaxQuant running, log: results/maxquant_run.log"
  else
    echo "=== continued at job $resume ($(date -u +%Y-%m-%dT%H:%M:%SZ))" >> "$LOG"
    echo "MaxQuant continuing at job $resume of $n_jobs, log: results/maxquant_run.log"
  fi
  podman run --rm --name "$CONTAINER" --pull never --platform linux/amd64 --security-opt label=disable \
    --ulimit nofile=-1:-1 -e "$OMP" -v "$work":/work "$IMAGE" \
    "$MQPAR_RUN" --partial-processing="${resume:-1}" 2>&1 | tee -a "$LOG" \
    || fail "MaxQuant stopped before the end, see results/maxquant_run.log; $continue_hint"
fi

# 7. collect output: combined/ to results/; with --workdir it is copied, then the work folder deleted
if [[ -d "$work/data/combined" && ! -d results/combined ]]; then
  if (( copy_mode )); then
    echo "copying combined/ to results/ ..."
    rm -rf results/combined.part
    cp -R "$work/data/combined" results/combined.part \
      || fail "copying combined/ to results/ failed; the work folder is kept, $continue_hint"
    mv results/combined.part results/combined
  else
    mv data/combined results/combined
  fi
fi
[[ -d results/combined/txt ]] || fail "no results/combined/txt, check results/maxquant_run.log"
if (( copy_mode )); then
  rm -rf "$work"
  echo "work folder deleted"
fi
echo "done: results/combined/txt"
```

Notes on the template:

- DIA library files listed in mqpar.xml (`<diaLibraryPaths>`, `<diaEvidencePaths>`, `<diaMsmsPaths>`) are handled like FASTA files (section 3, "DIA (MaxDIA)"). The runners of projects created before Laybourn_2024 lack this; for searches without library files they do the same.
- `OMP_THREAD_LIMIT=1` in the container: MaxQuant parallelises by running up to `--threads` task processes at a time. In MaxDIA, each process also calls XGBoost, whose OpenMP library (libgomp) otherwise starts up to one thread per CPU of the host. On a large server, 16 such processes exceeded the threads allowed (`libgomp: Thread creation failed: Resource temporarily unavailable`, section 9). With the limit, `--threads` is the number of CPUs the run uses. The runners of projects created before Laybourn_2024 lack the limit; their DDA searches do not load libgomp.

- `set -euo pipefail` stops the script at the first error. A failing MaxQuant run inside the `tee` pipe ends with a message that running the script again continues the run.
- The script is bash and also runs with macOS's bash 3.2. Run it as `./run_<project>.sh` or with `bash`, not by `source` in zsh.
- MaxQuantCmd prints `--version` and `--help` to stderr, hence `2>&1` in the run info.
- Messages name paths relative to the project folder, never complete host paths (section 10). The work folder of `--workdir` is named by its own name and the folder given on the command line. It never appears in `run_info.txt` or the log, which are kept in git.
- Checksums use `sha256sum` (Linux) or `shasum` (macOS). Checksumming large raw files takes a few seconds per GB.
- MaxQuant's `.index` files must be deleted on reruns with `--clean`, since a broken index from a failed run can be reused silently.
- `--dryrun` creates an empty `data/combined/proc`. The `rmdir` line removes it, so a manual dry run, or a runner that stopped before MaxQuant wrote anything, does not count as an unfinished run.
- A continued run skips the dry run and uses `results/dryrun.txt` of the original run for the job numbers; the unchanged checksums guarantee that the job list is the same. It also works when every job had finished and only step 7 was missing.
- A container left over from an interrupted run (for example after a SLURM job was killed) would block the container name. The script removes it, unless it is still running, in which case it stops: two MaxQuant processes on the same folder would corrupt the run.
- The disk space check runs after the `--clean` cleanup, so space freed by deleting previous results counts. The factor 2.2 is the larger of the two values measured in the tutorial projects (1.6 and 2.2 times the raw data). It is an estimate: the true need can be lower, which `--skip-disk-check` allows for, at the risk of a run that fails when the disk is full.

---

## 6. Agent workflow for a new dataset

1. Check that the podman image exists (section 1).
2. Inventory `data/`: raw files, FASTA files, sizes. A raw file of a few KB is a failed download. For a public dataset (for example PRIDE), download it with a script `get_data_<project_name>.sh` that checks each file's size and checksum and records them in a committed `data_manifest.tsv`, so the inputs can be fetched and verified again. Example: `projects/Liljedahl_2017/`. Check disk space first: MaxQuant's working files in `data/` and `combined/` need another 1.6 to 2.2 times the raw data size (measured in the tutorial projects), on top of the raw files.
3. Check every FASTA file:

```bash
grep -c ">" <db>.fasta                                 # entry count
head -2 <db>.fasta                                     # header format
grep -ciE "^>(rev_|decoy|##)" <db>.fasta               # must be 0
```

MaxQuant generates its own decoys (`REV__`) and adds common contaminants (`CON__`). A FASTA with decoys gives a wrong FDR.

4. Look for `parameter/mqpar.xml` and `parameter/design.txt`. Reuse them after the checks in section 3, or prepare new ones.
5. **Ask the user** about everything that cannot be derived from the data (list below). Present the proposed `design.txt` and the key parameters in one message and wait for confirmation.
6. Generate or update the parameter files, apply edits, verify with `--dryrun`.
7. Look for `run_<project_name>.sh`. If it is missing, create it from the template in section 5. For runs on a server, add `run_server.sh`, `setup.sh` and `environment.yml` (section 8).
8. Start the run through the runner script, in the background for long runs, and monitor the log.
9. Report: where results are, protein group and peptide counts from `summary.txt` or `proteinGroups.txt`, anything unusual in the log.
10. Downstream analysis goes into `analysis_of_results/`, reading from `results/combined/txt/`.

### Ask the user about

- **Instrument and acquisition type** (Orbitrap, Astral, timsTOF, DDA, DIA, TMT). Not derivable from file names.
- **Sample names and grouping**: which raw files belong to which sample or condition, whether replicates exist.
- **Fractionation**: whether several raw files form one sample.
- **Database**: whether the FASTA is complete for the organisms in the sample (for example host plus pathogen proteome), and whether additional databases should be added.
- **Modifications**: any deviation from the defaults, PTM enrichment, labels (SILAC, TMT).
- **Match between runs**: useful for several runs of similar samples, misleading for samples of very different composition.
- **Any conflict** between an existing mqpar.xml and the data (different file names, version, paths).
- **Before `--clean`**: deleting existing results, or discarding an unfinished run.

### May decide without asking

- Default search parameters from section 3.
- `numThreads` based on the CPUs podman can use (`podman info --format '{{.Host.CPUs}}'`).
- Experiment names derived from file names, if the user gave no names and the proposal is shown before the run.
- Creating a missing runner script from the template.

---

## 7. Output

`results/` after a run:

```
results/
├── combined/
│   ├── txt/            result tables
│   └── proc/           job logs, *.error.txt on failure
├── maxquant_run.log    full MaxQuant log
├── nohup.out           runner messages of background runs, not in git
├── dryrun.txt          job list
└── run_info.txt        image, version, input checksums
```

Main tables in `combined/txt/`:

| File | Content |
|---|---|
| `proteinGroups.txt` | protein level: identification, intensities, LFQ |
| `peptides.txt` | peptide level |
| `evidence.txt` | every peptide feature per raw file |
| `msms.txt` | every identified MS/MS spectrum |
| `summary.txt` | identification statistics per raw file |
| `parameters.txt` | parameter summary |

### MaxQuant 2.9.0 specifics

Relevant when adapting older tutorials or scripts:

- `proteinGroups.txt` has **no `Reverse` column**. Decoys are marked `+` in the `Decoy` column. Do not filter on `REV__` anywhere in `Protein IDs`: a target group can contain a `REV__` member (in `tutorial_galaxy`, gelsolin: `P06396;CON__Q3SX14;REV__Q6TDU7`).
- `Potential contaminant` is a column, `+` marks contaminants.
- `evidence.txt` protein columns are `Proteins`, `Leading proteins`, `Leading razor proteins` (plural).
- **LFQ intensity is 0 for proteins without at least one peptide quantified in two samples**, since MaxLFQ is built from pairwise peptide ratios. Older versions reported LFQ values for proteins seen in only one sample. For within-sample comparisons, use `Intensity`, or iBAQ. iBAQ is off in files generated with `--create` (`<ibaq>False</ibaq>`) and must be switched on before the run.
- Column positions change with version and sample count. Select columns by header name, case-insensitively (`Protein names` and `Protein Names` both occur).
- In pandas 3, `astype(str)` keeps missing values as `NaN`. Convert with `map(str, ...)` before joining text.
- MaxQuant's contaminant list contains human proteins (albumin, keratins). In human samples these can be genuine sample proteins. Filter only non-human contaminants in that case.

### Quality control

PTXQC runs natively in R on the host, not in the container. Place the call in `analysis_of_results/`:

```bash
Rscript -e "library(PTXQC); createReport('$(pwd)/projects/<project_name>/results/combined/txt')"
```

Use an absolute path. With a relative path, report rendering fails. Install once with `install.packages("PTXQC")`. PTXQC writes its report files into the txt folder it reads. This is the one accepted exception to the rule that analysis does not write into `results/`: it only adds files and leaves MaxQuant's tables unchanged. A rerun with `--clean` deletes the report together with `combined/`. PTXQC thresholds are tuned for cell lysate runs, so low-complexity samples (plasma, serum, purified complexes) fail some metrics without a quality problem.

---

## 8. Server runs

### Purpose

`run_server.sh` turns a fresh clone on a Linux server into a MaxQuant run with one command: it installs the host tools, builds the image, downloads the data and hands over to the runner script. It only prepares; the run itself is the runner's job (section 5). In a batch system such as SLURM, the batch script only needs to call `bash projects/<project_name>/run_server.sh`.

### Files

Three files in the project folder. Example: `projects/Bergant_2023/`.

| File | Content |
|---|---|
| `run_server.sh` | the entry point. Generic: it takes the project name from its folder. |
| `setup.sh` | installs micromamba if neither micromamba nor conda exists (to `~/.local/bin`, environments under `$MAMBA_ROOT_PREFIX`, default `~/micromamba`); creates the conda environment from `environment.yml` and recreates it when the file changed; builds the image if it is missing, and rebuilds it when `Dockerfile` or `.dockerignore` changed (section 1); checks that MaxQuant's native libraries find their dependencies in the image |
| `environment.yml` | host tools for the download and the checksums: python, curl, perl (`shasum`). MaxQuant needs nothing from it. `name:` must differ between projects, for example `maxquant_<project_name>`. |

For a new project, copy the three files and change `name:` in `environment.yml`. The project also needs `get_data_<project_name>.sh`, `run_<project_name>.sh`, `parameter/mqpar.xml` and `parameter/design.txt`.

### Requirements

- Linux x86_64 with bash, curl, tar and bzip2 (the last three for installing micromamba).
- Rootless podman (tested with 4.9.3). No .NET, Java or MaxQuant installation on the host.
- Internet access: micromamba and conda-forge, `mcr.microsoft.com` for the .NET base image, the Debian mirrors for `libgomp1`, and the data source (PRIDE).
- `MaxQuant_v.2.9.0/`, copied by hand to the repository root (not in git, section 10).
- Disk space for the raw data plus 2.2 times its size: in the project folder, or with `--workdir` in the work folder. The project folder then needs room for the raw data and `results/combined/`.

### Usage

```bash
git clone <repository> && cd maquant_tool                     # then copy MaxQuant_v.2.9.0/ here
bash projects/<project_name>/run_server.sh --dry-run          # checks only: no download, no MaxQuant
bash projects/<project_name>/run_server.sh --download-only    # environment, image and data
bash projects/<project_name>/run_server.sh                    # everything, then the MaxQuant run
bash projects/<project_name>/run_server.sh --threads 32       # runner options are passed through
bash projects/<project_name>/run_server.sh --workdir /tmp     # MaxQuant on the node's local disk (Batch jobs)
```

Run `--dry-run` first, once on the login node and once inside a batch job: podman can behave differently on the two.

### What it does

1. Separates its own options (`--dry-run`, `--download-only`) from the runner's, which it passes through.
2. Checks that the project's scripts and parameter files, `Dockerfile`, `.dockerignore` and podman exist, before anything expensive. Unsets `XDG_RUNTIME_DIR` if it points to a missing folder, and resets podman's state with `podman system migrate` if podman still lists a container from an ended job as running (see Batch jobs).
3. Runs `setup.sh`.
4. Activates the conda environment by its prefix: it finds the environment in `micromamba env list` or `conda env list`, puts its `bin/` first in `PATH` and sets `CONDA_PREFIX`. `conda activate` needs shell initialisation, which batch jobs lack, and a name alone is ambiguous when a server has several conda installations.
5. Checks the tools (`podman`, `curl`, `python3`, `shasum`) and podman itself: the image must start (`MaxQuantCmd 2.9.0`), and a file written in the container into the project folder must belong to the user.
6. Downloads the data with `get_data_<project_name>.sh`, which skips verified files. `--dry-run` stops before this step, `--download-only` after it.
7. Hands over to `run_<project_name>.sh` with `exec`: the runner replaces the process and receives signals directly, for example from SLURM at the time limit.

Every message has the form `[HH:MM:SS] step` or `[HH:MM:SS] ERROR: ...`, so a hanging run can be located in the batch log. Every step skips what exists, so a rerun repeats only what is missing.

### Batch jobs (SLURM)

- MaxQuant uses CPUs only, no GPU.
- Threads: the runner uses `SLURM_CPUS_PER_TASK` unless `--threads` is given. Memory: plan about 3 GB per thread (a run with 8 threads peaked at 20 GB).
- Time limit: when a job is killed, submit the same batch script again. The runner continues at the interrupted job (section 5); with `--workdir`, only on the same node (see Storage). `--clean` starts from job 1 instead.
- Storage: MaxQuant opens, writes and closes a great many files. On slow shared storage this can take far longer than the computing.
  - Seen with Bergant_2023 on a `fuse.mergerfs` pool of hard disks: a step that took 7 minutes on a Mac ran for 19 hours, at 2% CPU use. A small file write took about 34 ms in the project folder and 0.05 ms on the node's local NVMe disk.
  - Test it in a job, once in the project folder and once in `/tmp`: `time (for i in $(seq 200); do echo x >> .iotest; done); rm .iotest`. Local SSDs need well under 0.1 s; seconds mean slow storage.
  - `df -hT /tmp` and `lsblk -d -o NAME,ROTA,SIZE` show what a node's `/tmp` is on (ROTA 0: SSD).
  - On slow storage, run MaxQuant on the node's local disk with `--workdir`, for example `--workdir /tmp` (section 5). The runner copies the raw and FASTA files there (at 200 MB/s, 95 GB take about 8 minutes) and copies `combined/` back at the end. Ask for a time limit that fits the whole run.
  - A killed run continues only on the same node. To resubmit on that node, add `#SBATCH --nodelist=<node>`; the runner's first message and its error message name the node.
  - After an interrupted run, the work folder stays on its node and holds up to three times the raw data. If the run is not continued there, delete it, for example with `srun --nodelist=<node> rm -rf /tmp/maxquant_<uid>_<project_name>` (`id -u` prints the uid).
  - If the cluster empties `/tmp` or `$TMPDIR` at the end of every job, a killed run always starts again.
- A job killed while MaxQuant runs leaves podman's record of the container at "running", although its processes are gone. Podman 4.9 then refuses every command with `invalid internal status, try resetting the pause process with "podman system migrate"`, at least when the next job runs on the same node. `run_server.sh` detects this before the first other podman command and runs `podman system migrate`, which marks the container as stopped; the runner then removes it. Only containers whose processes are all gone are affected: a container that really runs keeps podman working, so the reset never stops a running MaxQuant.
- If compute nodes have no internet, run `--download-only` on the login node first.
- Podman stores images per user, in the folder that `podman info --format '{{.Store.GraphRoot}}'` prints. If it differs between the login node and the compute nodes, each node needs its own image, which `setup.sh` then builds there.
- A batch job inherits `XDG_RUNTIME_DIR=/run/user/<uid>` from the login session, but on a compute node without a login session this folder does not exist, and rootless podman cannot use it. `run_server.sh` unsets the variable; podman then keeps its runtime files in `$TMPDIR` or `/tmp`. For podman commands typed by hand in a batch job, run `unset XDG_RUNTIME_DIR` first.
- A server's `/etc/containers/containers.conf` can set `default_ulimits` above a batch job's open-files limit (seen: `nofile=1048576` against 131072). Rootless podman cannot apply it, and the container does not start. The scripts pass `--ulimit nofile=-1:-1`, which replaces the configured value with the job's own limit (section 2).
- Without a systemd login session, every podman call prints warnings such as `The cgroupv2 manager is set to systemd but there is no systemd user session available` and `Falling back to --cgroup-manager=cgroupfs`, and the first call on a node also prints `Failed to add pause process to systemd sandbox cgroup`. They are harmless: podman switches to cgroupfs by itself. They also land at the top of `results/dryrun.txt` and `results/maxquant_run.log`, and the scripts ignore them there. To silence the cgroup warnings, add the following to `~/.config/containers/containers.conf` (a per-user setting; the scripts do not change it):

  ```toml
  [engine]
  cgroup_manager = "cgroupfs"
  ```

### Checking podman on a server

```bash
podman --version
podman info --format 'rootless={{.Host.Security.Rootless}} storage={{.Store.GraphRoot}}'
grep "^$USER:" /etc/subuid /etc/subgid
```

| Check | Expected | Otherwise |
|---|---|---|
| `rootless=` | `true` | podman runs as root; files written by MaxQuant would belong to root |
| `/etc/subuid`, `/etc/subgid` | both list the user | rootless podman needs these entries; ask the administrators |
| `storage=` | the same folder on login and compute nodes | each node builds its own image (see above) |

`run_server.sh --dry-run` then tests the rest: the image starts, and podman writes files into the project folder that belong to the user.

---

## 9. Troubleshooting

| Symptom | Cause and fix |
|---|---|
| `Could not load file or assembly 'ThermoFisher.CommonCore.RawFileReader'` | MaxQuant was run natively on macOS. Use the container. |
| `... does not exist` for a path | Host path instead of `/work/...`, or the file is outside the mounted project folder. |
| `no .raw files in data/` from the runner, although raw files are there | Upper-case extension `.RAW`, as in many PRIDE datasets. The runner's `data/*.raw` pattern is case-sensitive. Save or rename the files as `.raw`. |
| `a finished run exists in results/combined` from the runner | Results from an earlier run. Confirm with the user, then rerun with `--clean`. |
| `data/combined holds an unfinished run, but ... differs from results/run_info.txt` | `mqpar.xml`, `design.txt` or a FASTA file changed after the unfinished run started, so it cannot be continued. Confirm with the user, then rerun with `--clean`. |
| `MaxQuant stopped before the end` | MaxQuant was stopped (`podman stop`, a SLURM time limit) or failed. After a stop, run the script again: it continues. After a failure, read the log and `data/combined/proc/<job>.error.txt` first; continuing repeats the failed job. |
| `data/combined in the project folder holds an unfinished run` with `--workdir` | That run was started without `--workdir`. Continue it without `--workdir`, or confirm with the user and add `--clean` to start again in the work folder. |
| A step runs for hours with little CPU use (a job's CPU efficiency of a few percent) | Slow storage under the project folder (section 8, batch jobs). Run with `--workdir` on a local disk. |
| `container mq_<project_name> is running already` | Another run of this project is active, possibly from an earlier batch job. Check `podman ps --filter name=mq_<project_name>`; stop it with `podman stop mq_<project_name>` if it is not wanted. |
| `not enough disk space` from the runner | Free space on the disk that holds the project, for example MaxQuant's working files in `data/` of finished projects (their results stay; a rerun with `--clean` recreates them). Ask the user before deleting anything. `--skip-disk-check` starts anyway. |
| Deleting files frees less disk space than expected (Mac) | The Linux VM that runs the containers can keep files open that a container has used, even after they are deleted on the Mac (`lsof +L1 \| grep <project_name>` lists them). Restart the VM: `podman machine stop && podman machine start`. This can also hide the space freed by `--clean` from the runner's disk space check. |
| `Unable to load shared library 'xgboost' or one of its dependencies` ... `libgomp.so.1: cannot open shared object file` (job "DIA library preparation") | The image lacks `libgomp1`, which MaxQuant's `libxgboost.so` needs (section 1). Pull the current `Dockerfile` and rerun `run_server.sh`: `setup.sh` rebuilds the image, and the runner continues the run and repeats the failed job. On the Mac, rebuild by hand (section 1). |
| `libgomp: Thread creation failed: Resource temporarily unavailable` (job "Library prediction 0" of MaxDIA) | Too many threads: each of the parallel MaxQuant processes started one OpenMP thread per CPU of the host. The runner sets `OMP_THREAD_LIMIT=1` in the container (section 5, notes on the template); runners without it need the line. Continue the run, or rerun with `--clean`. |
| `libraries missing in localhost/maxquant:2.9.0` from `setup.sh` | A native library in `MaxQuant_v.2.9.0/bin/` needs a library the image lacks. Add the Debian package that provides it to the `apt-get install` line of the `Dockerfile`; `setup.sh` then rebuilds the image. |
| `the MaxQuant image does not start` from `run_server.sh` | The lines after the message are podman's output. A broken build: `podman rmi localhost/maxquant:2.9.0`, then `setup.sh` builds it again. |
| `files written in the container do not belong to you` | Podman does not run rootless, or the user has no entries in `/etc/subuid` and `/etc/subgid` (section 8). |
| `podman cannot write to the mounted project folder` | Missing write permission on the project folder, or a security module other than SELinux blocks the mount. Run the failing `podman run` command by hand to see the error. |
| `invalid internal status, try resetting the pause process with "podman system migrate": could not find any running process` | A job ended while a container ran; podman still lists it as running (section 8, batch jobs). `run_server.sh` runs `podman system migrate` by itself; for podman commands typed by hand, run it once. Without the fix, `setup.sh` reports `building the MaxQuant image failed`, because `podman image exists` fails with the same error. |
| Podman warnings or errors about `XDG_RUNTIME_DIR` or `/run/user/<uid>` | The variable points to a folder that does not exist, as in batch jobs without a login session. `run_server.sh` unsets it (section 8, batch jobs); before podman commands typed by hand, run `unset XDG_RUNTIME_DIR`. |
| `crun: setrlimit RLIMIT_NOFILE: Operation not permitted: OCI permission denied` | `default_ulimits` in the server's `containers.conf` is higher than the user's open-files limit (`ulimit -Hn`). The scripts pass `--ulimit nofile=-1:-1` (section 2); add it to podman commands typed by hand. `--ulimit host` does not help, because podman applies the configured value anyway. |
| Podman warnings `no systemd user session available`, `Falling back to --cgroup-manager=cgroupfs` | Harmless; podman uses cgroupfs instead. To silence them, see section 8, batch jobs. |
| `We do not support FAIMS DIA LFQ` (dry run) | FAIMS-MaxDIA (`FDIA`) has no LFQ in MaxQuant 2.9.0. For data with one FAIMS compensation voltage, use `--LCMSType DIA` (section 3, "DIA (MaxDIA)"). |
| `AccessViolationException` in `ThermoFisher.CommonCore.RawFileReader ... ScanEvent.CompareTo`, `qemu: uncaught target signal 6` | The x64 emulation on the Mac cannot read these raw files (seen with Laybourn_2024: Orbitrap Exploris 480, FAIMS, DIA). Run on a Linux x86_64 server. The container can hang after the crash: `podman stop` it, and delete the `qemu_dotnet_*.core` file it leaves in the project folder. |
| `Error creating mqpar.xml: Exception has been thrown by the target of an invocation` | Seen now and then with `--create` in DIA modes on the Mac, with a truncated mqpar.xml. Repeat the call. |
| `zsh: no matches found` | zsh aborts a command when a wildcard matches nothing. Name files explicitly, or use the bash runner script. |
| A job fails | Read `combined/proc/<job>.error.txt`. |
| Run is slow (Mac) | x64 emulation in the podman machine costs speed. Check the machine's CPUs and memory with `podman machine inspect`. On a Linux x86_64 server, the image runs without emulation. |
| Multi-line command breaks | A `\` must be the last character of the line. |

## 10. Repository notes

- **No complete host paths in any committed file**: no `/Users/<name>/...` or other home folder paths in scripts, logs, docs or parameter files. Scripts print paths relative to the project folder. The `/work/...` container paths in mqpar.xml are required by MaxQuant and reveal nothing about the host. MaxDIA logs contain a warning of MaxQuant's XGBoost library with the path it was built in (`.../xgboost_v1.7.5/xgboost/src/...`); it is part of MaxQuant's binary, not a host path, and the check skips it. Check before every commit, the command must print nothing:

```bash
{ git grep -n -I -E "/Users/[A-Za-z]|/home/[a-z]" ; git ls-files -o --exclude-standard | xargs grep -n -I -E "/Users/[A-Za-z]|/home/[a-z]" ; } | grep -v "/xgboost_v1.7.5/xgboost/src/"
```

- `MaxQuant_v.2.9.0/` contains MaxQuant's binaries and Thermo's RawFileReader DLLs. Both are distributed under their own licenses, which restrict redistribution. Keep this folder out of git.
- Raw files and MaxQuant output are large. Keep them out of git. Keep `run_info.txt`, `dryrun.txt` and the log, since they document the run. Commit them only after the run has finished. `nohup.out` is ignored: it duplicates the log plus a few runner messages.
- Papers (PDF) may be kept in a project folder for reference, but stay out of git.

`.gitignore` of this repository:

```
.DS_Store
__pycache__/
/MaxQuant_v.2.9.0/
/projects/**/data/
/projects/**/results/combined/
/projects/**/results/nohup.out
/projects/**/parameter/mqpar_default.xml
/projects/**/analysis_of_results/figures/
/projects/**/analysis_of_results/tables/
/projects/**/analysis_of_results/msstats/FeatureLevelData.tsv
/projects/*/*.pdf
```
