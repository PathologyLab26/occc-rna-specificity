# RNA signatures in ovarian clear cell carcinoma

**Testing the gene specificity of RNA signatures for ARID1A and PIK3CA in ovarian clear cell carcinoma**

This is the computational workflow for Supplementary Code 1. It evaluates whether two RNA rules make different choices when the DNA records of two tumors differ. The main comparison uses 197 development cases and 92 external primary cases. The direct comparison uses 19 and 14 of those external patients, giving 266 overlapping pairs. The bootstrap samples patients and reconstructs their comparisons.

The code reconstructs comparisons of two specimens. It does not assign an individual diagnosis, predict benefit from treatment or identify the location of a mutation. The release contains no direct personal identifiers, original expression matrices, raw images or pretrained image weights. Small reference tables include public sample accessions, aggregated quality checks and pair indices. Keep derived patient-level files private. All analysis scripts operate offline. Only the optional fetcher contacts public data providers, and only with the download flag.

## Check the main finding from two small source files

This check only needs Python 3.12 and the original external study's [Additional files 2 and 3](https://doi.org/10.1186/s13000-023-01358-0). The two files together are 351,742 bytes. The frozen coefficient table is already included. From the folder containing this README, use a new input folder outside the checkout. Review the source terms first.

```text
python -B fetch_inputs.py "../occ-inputs" --example --download
python -B quick_check.py "../occ-inputs/data"
```

If downloading manually, place the exact files under the relative paths in [the main manifest](support/inputs.csv). Only the first command contacts a network service. You can omit it for inputs you already have. For the 10,000 fixed-rule patient resamples, install NumPy 2.3.5 and run `python -B quick_check.py "../occ-inputs/data" --intervals`.

| External evaluation | ARID1A | PIK3CA |
|---|---:|---:|
| Separate rules, other gene held constant (S) | 68.51% | 67.86% |
| Shared coefficients, same comparison | 65.28% | 65.58% |
| Separate rules, opposite records (D) | 55.26% | 59.40% |
| Shared coefficients, opposite records | 47.74% | 52.26% |

The two original rules selected the same specimen in 181 of 266 direct comparisons. Both were correct in 62. These comparisons reuse 33 of 92 cases. The shared rule gives the same answer for either gene, so it cannot make two correct choices on an opposing pair. The short check uses external observations and frozen coefficients. It does not refit the development models or repeat the joint resampling in Fig. 2D.

## Prepare the full workflow

Clone the repository or extract the entire archive to a fresh, short, writable path that preserves the UTF-8 filenames. Open a terminal at the level of `run.py`. Keep all subdirectories together. Use normal Python mode, with assertions enabled. In the GitHub edition, first run `python -B prepare.py` once. This restores the small reference tables, plotting inputs and fixed support CSVs from `tables.zip`. In the journal edition, those tables are already in place. The first two checks use the Python standard library only. On Windows, the data-reading helper starts R in a UTF-8 locale so it can read non-ASCII paths. If a system has restrictive path-length limits, extract to a short local path. Use the repository root for all relative paths.

```text
python -B scorer/check_scorer.py
python -B verify.py --package
Rscript --vanilla figures/Figures.R figures
```

The first command checks ties, order reversal, signs and invalid inputs using synthetic examples. To apply the published weights to two comparable samples, supply an input CSV with the columns `feature,first,second` and one row per feature as listed in `scorer/Supplementary_Data_1_RNA_rules.csv`. Run `python -B scorer/score_pair.py pair.csv`. The returned word indicates the selected sample or a tie. The signed sum is not a probability.

The R command redraws Figures 1–6 and S1–S12 from the supplied 47 plot source files into `figures/out`. Some design labels, annotations and the illustrative example are specified in the R script. Plotting uses the fixed publication data. A model refit does not rewrite those inputs. After changing any analysis, reconcile its output with the figure data and annotations before drawing revised plots.

## Environment and installation

The tested system used 64-bit Windows, Python 3.12.14 and R 4.5.0. Python versions are in `requirements.txt`. Use a separate environment, with the CPU builds of PyTorch 2.9.1 and torchvision 0.24.1. R packages include openxlsx 4.2.8.1, glmnet 4.1-10, ragg 1.4.0, Matrix 1.7-3 and jsonlite 2.0.0. An R installation with its recommended packages and the dependencies of these packages is needed. No GPU is required. On other platforms, preserve Unicode paths and use a UTF-8 locale. Font metrics, compressed file bytes, optimized numeric libraries and stochastic optimizer details can differ between environments. The precise workflow was tested on Windows.

For the full workflow on 64-bit Windows, create a clean Python 3.12 environment and install the pinned versions from PyPI. The tested installation used the standard win_amd64 wheels and ran on CPU. Rscript must be available on the path or passed explicitly. The short check above needs neither R nor PyTorch.

```text
python -m pip install --only-binary=:all: -r requirements.txt
python -m pip check
```

For R, install the listed versions of openxlsx, glmnet, ragg, Matrix and jsonlite, including their dependencies. Check the R session before running the analysis.

```text
Rscript --vanilla -e "sapply(c('openxlsx','glmnet','ragg','Matrix','jsonlite'), function(x) as.character(packageVersion(x)))"
```

## Public input files

1. `support/inputs.csv` lists the 44 original files with relative paths, accession or publication, retrieval URL, file size and SHA-256. Recreate that directory tree under a data root. Keep the files in their original formats. Manifests describe the versions used in this study. A link may change over time. Obtain files from authorized sources under their own terms. Some entries are documentation for audit purposes.
2. `support/count_sources.csv` lists two additional public workbooks. Save the unmodified downloads under their listed names in a second directory. The distribution calculation uses only published group counts. It does not load an additional independent expression cohort.
3. `support/features.csv` is the fixed 141-entry mapping, including the 118-input flags. Additional support files preserve source-specific eligibility checks, public sample mappings, image integrity and the original quality review. The original human quality observations are inputs. The program does not repeat the human review. Some filenames, supporting column headings and logs are in Chinese.
4. Original public files and the pretrained image weights stay outside this archive. Do not distribute the resulting `local` directory. It contains intermediate arrays and coded comparisons. Treat original licenses and data access conditions independently of this software.
5. `context/sources.csv` lists 24 additional publicly accessible resources, their paths, URLs and hashes. Save them unchanged beneath EXTRA_ROOT. These include a regulatory source for the list of substitutions and the query results used for the public MSK-50K records. A live database can change ordering, content or metadata at any time. Check file hashes before use. The raw files are outside this repository.

### Optional retrieval

The three lists cover 70 input files (2,514,250,441 bytes after selecting the required members). Review the original terms before downloading. Point `INPUT_ROOT` to a new folder outside the checkout, with adequate space. Set `DATA_ROOT`, `COUNTS_ROOT` and `EXTRA_ROOT` below to its `data`, `counts` and `extra` subfolders. The first line lists missing files only. The second line performs the downloads.

```text
python -B fetch_inputs.py "INPUT_ROOT"
python -B fetch_inputs.py "INPUT_ROOT" --download
```

To retrieve only one entry, add `--group data --file "01_Bolton/RNA.clusters.minimum.txt"`. The tool checks byte counts and SHA-256, skips verified files and refuses to replace mismatched files. If a host is unavailable or content changes, obtain the matching version via the original provider. Never edit a hash to make a different file pass. The MSK queries in particular can change over time. No authentication or data-use permissions are supplied.

For individual files of 30 million bytes or more, the fetcher requests 2 MiB ranges. It keeps a partial file outside the checkout if interrupted. Repeat the command in the same folder to resume. The completed file must match the entire recorded digest. Add `--workers 2` for two concurrent ranges if permitted by the source. Stop any prior download of the same file first. If the provider does not serve byte ranges, use `--single-stream` to request a fresh transfer. An unverified partial file is never an input.

**OV511 is a ZIP archive.** Four manifest entries have the same URL at [Zenodo record 17418856](https://zenodo.org/records/17418856). The fetcher requests only the four ZIP members by byte range and checks each compressed member header, uncompressed size, CRC-32 and SHA-256. The full archive is about 3.06 GB. If range requests are unavailable, download `OV511_Visium_data-files.zip` manually. Copy only the four files named in the manifest from its `OV511_Visium_data-files` subfolder to `DATA_ROOT/13_OV511` and run the input verifier. Do not rename the ZIP as one of these files.

## Full reconstruction

Replace DATA_ROOT, COUNTS_ROOT and EXTRA_ROOT with the corresponding directories. If needed, append `--rscript "path/to/Rscript.exe"` to the run command. Leave the process in a normal Python environment with the dependencies above. The main analysis includes permutations, resampling, simulation and CPU image processing. Keep the directory writable and allow space for intermediates. The first data manifest alone represents about 2.36 GB. The local directory requires additional working space.

```text
python -B verify.py --package --data "DATA_ROOT" --counts "COUNTS_ROOT" --extra "EXTRA_ROOT"
python -B run.py all --data "DATA_ROOT" --counts "COUNTS_ROOT"
python -B run_context.py --data "DATA_ROOT" --extra "EXTRA_ROOT"
python -B run_review.py --data "DATA_ROOT"
python -B run_specificity.py --data "DATA_ROOT" --workers 2
python -B verify.py --outputs --figures --tables
Rscript --vanilla figures/Figures.R local/plots
```

When passed `--data`, the verifier also checks how 200 public RNA links yielded 199 matches and 197 unique eligible patients in the development data. It recounts 727 entries in the external study's DNA list. This is a check on the source documentation in the first subsection of the Supplementary Methods (Data sources and linked assays). The case-level target labels come from the mutation workbook.

The final two commands check the reconstructed results and redraw the plots from the new run. Use the repository root as the working directory. The plotting command in the earlier section uses the supplied tables for quick review. The commands here regenerate 43 numerical tables from the local outputs and use the four fixed layout files for the study design and worked example. `verify.py --figures` checks all 47 tables against the distributed copies and saves them to `local/plots/data`. R writes the new figures to `local/plots/out`. Text labels, coordinates and some annotations are fixed to the published analysis. The script verifies this analysis and will flag differences if you change the model, input files or study design.

### Rebuild the data behind Supplementary Data 1–16

After the full analysis, `python -B verify.py --tables` writes 81 CSVs to `local/supplementary`. It does not require Excel. Use the CSVs for numeric checks. The workbook styling, index sheets, notes and spreadsheet formulas are outside this command. This set of **81 table sources** overlaps the **83 analysis checks** in `reference/`. The two counts refer to different sets. The two additional input manifests are in `support/count_sources.csv` and `context/sources.csv`.

| Supplementary Data | Contents and source in this run |
|---|---|
| 1 | Weights for 118 inputs rebuilt from the 141-row coefficient table and the input map |
| 2–4 | External sensitivity estimates, paired changes and contributor counts from external analysis files 18–20 |
| 5–6 | Source holdouts, direct training comparisons and refits from the direct analysis |
| 7 | The fixed 44-file source inventory, copied from the package |
| 8–11 | Alignment, restrictions, training and model controls, combined by series and comparison or stacked with an analysis label |
| 12 | `Data_12/` holds 21 sensitivity files including the simulation and intermediate results. The nine sheets display selected columns and results |
| 13–14 | `Data_13/` and `Data_14/` hold 16 molecular-context and eight substitution-related tables, respectively |
| 15–16 | `Data_15/` and `Data_16/` hold 17 additional checks and eight specificity analyses, including the 266 direct comparisons |

The command checks output dimensions and reports exact file matches. For files 1–11, checks use the SHA-256 of each original CSV. For 12–16, each local file is compared to its corresponding reference. For some environments, line endings or floating-point differences can alter file hashes. Examine any reported differences before using the outputs. No participant identifiers or raw expression values are needed to compare these aggregate tables. Numerical row and column indices in the direct grid refer to patients within that analysis only.

### Where the figures come from

Within each folder, the numbers below are the prefixes of the scripts. Run the entry points in the order above. Numeric rows come from `local`, while plotting uses CSV files with the indicated prefix. The first three figures are a useful place to start.

| Figure | Computation | Plot tables and interpretation |
|---|---|---|
| 1 | `core/01`, `04` and `06`, `verify.py --data` | `F1_` is a fixed flow diagram. Recheck cohort counts against `S1_cases`, `local/01_输入核验` and `local/04_外部评价`. |
| 2 | `core/02`, `05–07`, `28` and `run_specificity.py` | `F2_` covers S, D, the four strata, 266 decisions and the shared comparator. See `local/specificity/01_concordance.csv` and `local/specificity/03_direct_grid.csv`. |
| 3 | `shared_choices/01–04` and `sensitivity/07` | `F3_` separates same-record agreement, training permutations and the 173-patient matched-training changes. |
| 4 | `context/01–04`, `09`, `review/02` and `review/04` | `F4_` covers additional records and restrictions. See `local/specificity/08_references.csv` for the alternate reference contrasts in Table S18. |
| 5 | `context/04–11` | `F5_` covers substitutions and internal holdouts. Check the difference between removing test pairs and rebuilding without a source. |
| 6 | `sensitivity/04`, `06`, `review/04`, `run_specificity.py` and `specificity/elastic_stability.R` | `F6_` covers comparisons, cycles, refitting and repeated selection of predictors. |
| S1–S2, S7–S9 | `core/01–10`, `sensitivity/03` | The group counts, recurrent series, direct decisions, source weighting and sensitivity results use their corresponding `S#_` files. S7 also uses the F2 matrix and a fixed worked example. |
| S3–S5, S10–S11 | `core/11–22`, `25` and `review/02–03` | Histological compartments, tissue mixtures, image transfer, cell-type and RNA quality checks. Tissue observations retain their study-specific units. |
| S6, S12 | `sensitivity/01` and `review/01` | These panels use simulated cohorts. They do not add clinical observations. |

A full run writes derived results to `local`. Use a fresh extraction for each full reconstruction. Several routines reject inconsistent existing files and verify intermediate hashes. Do not start multiple rebuilds in the same extraction. If the top-level command stops, the last printed file identifies the stage. Check input integrity and dependencies before repeating a stage.

## Smaller runs and result map

For smaller runs, replace `all` with one of the following tasks. The same options can be passed throughout. Do not run both `primary` and `full` in one working tree. The latter includes the former.

| Task | Prerequisite | Contents and locations |
|---|---|---|
| primary | Original inputs and R | Development, label permutations, fixed RNA choices, linked external records, patient bootstrap, conditional tests and tissue fraction checks. See local/04_外部评价, local/05_标本构成 and local/10_独立复核. |
| full | Original inputs and R | Primary plus refitting, direct training and shared choices. See local/12_事后直接比较对照 and local/02_追加核验. |
| checks | full and R | Independent rebuild and R comparison files in local/04_复核, plus the scorer tests. |
| sensitivity | full, R and Python classifier packages | Input overlap, weighting, precision, elastic net, mpmp, matched training permutations and the exact recurrent subset calculation under local/sensitivity. |
| distributions | full and the two workbooks | Composition-only calculations in local/sensitivity/05_mixes.csv. |
| simulation | No patient data | Run `python -B run.py simulation` alone for S3 and S16. Outputs go to local/simulation and local/sensitivity/01_power. The grid uses 72 settings. |
| tissue | full, tissue and image inputs | Regional mixtures, donor-specific checks, spatial eligibility and images. See local/06_显微分区, local/07_单核与单细胞 and local/08_空间与图像. |

The main sensitivity files are in `reference/sensitivity`. These CSV files contain the full precision values behind Supplementary Data 12, including additional draws and coefficients. The core aggregate outputs in `reference` give extra checks for primary analyses and controls. The reference CSVs serve as comparison targets. They are never fitted or scored as observations. `verify.py --outputs` compares 83 selected CSV files with those reference values after a full run. It checks text and matrix dimensions exactly and uses small numeric tolerances when bytes differ. Comparisons are most reproducible with the reported environments and input hashes.

The two sets of simulations answer different design questions. The original four-group design in S3 and the two-group grid in S16 use different random draws. Results for the second target from the single-specimen comparator in S18 reuse the same external sample. They remain exploratory. S19 reweights the existing estimates without adding predictions.

## Molecular context and additional checks

The three extensions run in sequence after the original `all` task. Supply the absolute path to Rscript to run.py, run_context.py and run_specificity.py if needed. R also needs the jsonlite package. Normal Python mode and assertions are required. The endpoints S and D, frozen coefficients and original comparisons are retained. All molecular context and additional checks that follow are exploratory.

* `context/01–03` link the original records, reproduce all 8,372 external decisions, refit with restrictions and compare equal-sized deletions. `context/04–05` audit records in the additional DNA series. `context/06–08` evaluate source holdouts and the definition of the PIK3CA target. `context/09–11` give descriptive intervals, an independent R reconstruction, worst-case deletion bounds and complete source exclusions. The 24 CSV tables in `reference/context` correspond to Supplementary Data 13 and 14. H denotes the 12 listed substitutions, O denotes other PIK3CA records, R in a mutually exclusive class denotes a PTEN or PIK3R1 record without PIK3CA, and N denotes none recorded. Outside the four-class analysis, noR removes any PTEN or PIK3R1 record regardless of PIK3CA. Match a literal reported substitution only. A nonmatch cannot decide trial eligibility.
* `review/01` extends the two-group simulations. Each of 26 scenarios uses 3,000 simulated cohorts and 10,000 resamples per cohort. `review/02` checks the published clusters, held-out sources, RNA quality and bootstrap halves. `review/03` re-reads the GSE224334 count matrices using the same marker definitions as the original pipeline. `review/04–05` check mutation categories, cycles, pre-immunotherapy treatment groups, direct decisions and source weights. The 17 tables in `reference/review` correspond to Supplementary Data 15. Temporary cell_*.csv files record completed simulation settings. Reproducing machine-level outputs is easiest on the tested system.
* The labels "All" for held-out sources in review/03_penalty.csv pool every available stratum. The prespecified S summary requires both strata in a source. review/17_source_weights.csv reports both calculations. The 36-pair analysis in context/24_target_exclude.csv refits after removing COEUR from the entire process. The corresponding column in context/18_target_sites.csv removes test pairs alone. These operations answer distinct questions.
* `run_specificity.py` and `specificity/elastic_stability.R` produce the eight tables for Supplementary Data 16 in `local/specificity`. The shared rule averages the 118 fitted coefficient pairs before taking the sign. The alternative common rule is trained only on both-versus-neither pairs. The code reuses the 10,000 development and external resamples and the first 500 development resamples for elastic-net selection stability. In the development variant-class checks, the source denominator is the number retained in that source after each exclusion. The recurrent series is evaluated separately. Outputs 01 and 07 also supply the new panels in Figures 2 and 6. The four-series substitution analysis and five-series DNA context have different denominators. The 08 table compares all four groups within each of five series. Keep the distinct sources separate. Use one to four workers for R, depending on memory. Keep Python threads at one for BLAS operations.
* The additional analyses use known external results and are exploratory. No new independent validation cohort was added. Direct grid codes are 0 for neither correct, 1 for A only, 2 for P only and 3 for both correct. In the data tables, 00, 10, 01 and 11 denote absence or presence of the two records, with A first. Read these codes as text.
* For verification, verify.py checks the supplied reference CSV files, the data manifests and text/number agreement. The package manifest excludes itself and is used before any analysis. The root directories containing personal or raw inputs must remain outside this package.

## Attribution and scope

See `MPMP/NOTICE.txt` and `MPMP/LICENSE.txt` for the unmodified third-party source, its license and how the training function was adapted. Refer to the manuscript and its data citations for the original studies. This distribution contains the analytical workflow, fixed quality and mapping inputs, the independent checks and figure sources. The optional fetcher obtains the specified versions when the upstream sources are available. Clinical annotations, publication formatting and earlier decisions on inclusion remain outside the automated workflow. The supplied BSD 3-Clause license applies to the specified third-party component. No redistribution rights for the original datasets or pretrained weights are implied. Please cite the relevant source studies and identify the exact code version used in any reproduction report.
