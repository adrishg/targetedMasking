# Targeted Masking

[![Open the Targeted Masking notebook in Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/adrishg/targetedMasking/blob/main/targetedMasking_AF2_v1_Cav12_vsd2Test.ipynb)
[![Walkthrough guide](https://img.shields.io/badge/guide-full--channel%20walkthrough-16a34a)](docs/WALKTHROUGH.md)
[![Analysis repository](https://img.shields.io/badge/analysis-vgic__mutants-2563eb)](https://github.com/adrishg/vgic_mutants)
[![Hugging Face dataset](https://img.shields.io/badge/%F0%9F%A4%97%20data-structural%20ensembles-ffcc4d)](https://huggingface.co/datasets/adrishgz/vgic-mutant-structural-ensembles)
![Python 3.10+ (standard library only)](https://img.shields.io/badge/python-3.10%2B%20%C2%B7%20stdlib%20only-3776ab)
[![License: MIT](https://img.shields.io/badge/license-MIT-green)](LICENSE)

<img src="./assets/targeted-masking_masked_-conformational-sampling_bgless.png" alt="Targeted masking and conformational sampling" width="300" align="right">

Targeted Masking is an AlphaFold2/ColabFold workflow for hypothesis-driven conformational sampling.
It selectively masks user-defined columns of a multiple sequence alignment (MSA) while retaining the
query sequence and the evolutionary information outside the selected region.

The goal is not to force AlphaFold2 toward a chosen structure. The goal is to relax local evolutionary
constraints at mutation sites or conformationally variable regions while preserving the broader MSA
context that helps AlphaFold2 model large proteins accurately.

## Rationale

AlphaFold2 has learned general principles of protein structure, but predictions of large multidomain
proteins still benefit strongly from the residue-coupling information encoded in an MSA. For
voltage-gated ion channels, an intact MSA helps maintain the transmembrane fold, pore architecture,
domain packing, and long-range relationships across a very large sequence.

That evolutionary information can also favor the dominant sequence-compatible geometry. At mutation
sites or regions known or suspected to participate in alternative conformations, a strong local MSA
signal may reduce structural variability and bias repeated predictions toward one basin. Removing too
much MSA information is not an ideal solution because it can compromise the global accuracy gained
from homologous sequences.

Targeted masking is a middle ground:

- keep the query sequence unchanged;
- retain the MSA outside the selected region;
- mask selected alignment columns in homologous sequences;
- generate vanilla and targeted-masked ensembles under otherwise matched settings;
- test whether variability increases locally without disrupting the rest of the protein.

Candidate targets include mutation sites, voltage-sensor segments, intracellular gates, flexible
linkers, ligand-coupling motifs, and other regions supported by a structural or functional hypothesis.

This is a sampling strategy, not a state classifier. Increased variability does not by itself prove
that additional models represent functional conformations. Predictions require convergence checks,
structural-quality control, comparison across independent seeds, and validation against experimental
structures.

## Workflow

<p align="center">
  <img src="assets/Figure_1.png" alt="Overview of targeted MSA masking: default vs. targeted-masked WT and mutant MSAs, AlphaFold2 prediction with 10 recycles, recycle-convergence and quality filtering, structural feature measurement, and hypothesis generation" width="100%">
</p>

*Figure 1. (A) Targeted masking replaces homolog residues with `X` only at chosen positions (masked
positions, blue; mutated position, green), keeping the query and every other column intact. Matched
ensembles are filtered for recycle convergence (`r0–r10`) and quality before structural features are
measured. (B) Comparing **vanilla WT** (beige), **vanilla mutant** (slate-grey), and **targeted-masked
mutant** predictions: reducing local MSA-derived constraints (blue) around a mutated residue (green)
makes alternative local contact geometries accessible without disrupting the unmasked channel scaffold.*

### Two kinds of masked positions

| | **Percentage masking** | **Full masking** |
|---|---|---|
| What happens | Each homolog residue at the position becomes `X` with probability *p* (e.g. 50%) | Every homolog residue at the position becomes `X` |
| Typical use | Regions expected to move: voltage sensors, S6 gate, linkers | Mutation sites |
| Colab | `percent_mask_positions` + `mask_percent` slider | `full_mask_positions` |
| Command line | `--stochastic-mask A:…` + `--channel-mask-percent 0.5` | `--mask A:…` |

The manuscript ensembles used **50%** percentage masking. 0% is equivalent to vanilla at those positions,
and 100% is equivalent to full masking.

### Which tool should I use?

| I want to… | Use |
|---|---|
| Follow a visual step-by-step tutorial from a single VSD to full 4-domain mutant channels | [**Full-Channel & Mutant Walkthrough (`docs/WALKTHROUGH.md`)**](docs/WALKTHROUGH.md) |
| Inspect pre-executed examples on GitHub or run targeted masking interactively with a slider and mutant-aware 3D overlay | Pre-loaded Colab notebooks below ([VSD-II demo](targetedMasking_AF2_v1_Cav12_vsd2Test.ipynb) · [Ca<sub>V</sub>1.2 G406R](targetedMasking_AF2_Cav12_G406R_trimmedChannel.ipynb) · [Na<sub>V</sub>1.5 IFM→QQQ](targetedMasking_AF2_Nav15_QQQ_fullChannel.ipynb)) |
| Generate many masked MSAs for LocalColabFold / HPC ensembles (monomers, homomers, heteromers) with audit reports | [`scripts/targetedMasking.py`](scripts/targetedMasking.py) |
| Reproduce the manuscript analyses, figures, ensembles and MSAs | [`vgic_mutants`](https://github.com/adrishg/vgic_mutants) + [Hugging Face dataset](https://huggingface.co/datasets/adrishgz/vgic-mutant-structural-ensembles) |

The companion [VGIC mutant ensemble analysis](https://github.com/adrishg/vgic_mutants) repository
implements the downstream evaluation for Cav1.2, Nav1.5, and Kv2.1. It compares vanilla and
targeted-masked ensembles using convergence-filtered distance distributions, mutation-site analyses,
structural integrity checks, and experimental PDB references.

## Repository contents

- **Pre-loaded ColabFold notebooks** (pre-executed with real GPU outputs so you can inspect results directly on GitHub or launch in Google Colab):
  - [`targetedMasking_AF2_v1_Cav12_vsd2Test.ipynb`](targetedMasking_AF2_v1_Cav12_vsd2Test.ipynb): quick single-domain demo (**Ca<sub>V</sub>1.2 VSD-II**, `139 aa`, `36` sites at `50%`).
  - [`targetedMasking_AF2_Cav12_G406R_trimmedChannel.ipynb`](targetedMasking_AF2_Cav12_G406R_trimmedChannel.ipynb): C-terminally trimmed 4-domain mutant channel (**Ca<sub>V</sub>1.2 G406R**, `1,685 aa`; single-site `R406` at `100%` + `267` VSD/pore sites at `50%` demo; manuscript production `v3` masked `402–406` at `100%`).
  - [`targetedMasking_AF2_Nav15_QQQ_fullChannel.ipynb`](targetedMasking_AF2_Nav15_QQQ_fullChannel.ipynb): full 4-domain motif mutant channel (**Na<sub>V</sub>1.5 IFM→QQQ**, `1,572 aa`; `Q1169–Q1171` at `100%` + `190` `nav15_v2` sites at `50%`).
- [`docs/WALKTHROUGH.md`](docs/WALKTHROUGH.md):
  step-by-step visual walkthrough covering construct trimming, percentage vs. mutant-site masking, mutant-aware 3D visualization, and full-channel metric interpretation.
- [`scripts/targetedMasking.py`](scripts/targetedMasking.py):
  standalone A3M masking for monomers, homomers and heteromers, with query-column numbering
  ([`a3m_masking.py`](scripts/a3m_masking.py) and [`masking_cli.py`](scripts/masking_cli.py) are its shared code; see [`docs/ROBUST_A3M_MASKING.md`](docs/ROBUST_A3M_MASKING.md)).
- [`tests/test_a3m_masking.py`](tests/test_a3m_masking.py):
  regression tests for insertions, gaps, chain boundaries, query preservation, and output verification.

## Quick start

For verified standalone masking, use [targetedMasking.py](scripts/targetedMasking.py).
It detects monomer, homomer (dimer, trimer, ...) or heteromer from the A3M header.
It replaces the earlier `targetedMasking_multimer.py`. See the
[A3M format and validation guide](docs/ROBUST_A3M_MASKING.md) for compact
homomers, paired/unpaired heteromers, separate subunit files, dry runs and audit
reports. Compact shared blocks require `--all-copies`; headers are preserved.
The notebook applies the same query-column rule, preserves the ColabFold header,
writes one line per sequence and re-reads the masked A3M to verify it before prediction.

### Pre-loaded Colab notebooks & mutant-aware visualization

| Pre-loaded Notebook | Construct (`length`) | Mask Setup | Open in Colab |
|---|---|---|---|
| [`targetedMasking_AF2_v1_Cav12_vsd2Test.ipynb`](targetedMasking_AF2_v1_Cav12_vsd2Test.ipynb) | Ca<sub>V</sub>1.2 VSD-II (`139 aa`) | `36` VSD positions at `50%` (`5` models/branch; ~8 min on T4) | [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/adrishg/targetedMasking/blob/main/targetedMasking_AF2_v1_Cav12_vsd2Test.ipynb) |
| [`targetedMasking_AF2_Cav12_G406R_trimmedChannel.ipynb`](targetedMasking_AF2_Cav12_G406R_trimmedChannel.ipynb) | Ca<sub>V</sub>1.2 G406R (`1,685 aa`, C-term trimmed) | **`R406` at `100%`** (green) + `267` sites at `50%` (blue; single-site demo; manuscript `v3` masked `402–406` at `100%`; `1` model/branch, fast kernels; L4/A100) | [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/adrishg/targetedMasking/blob/main/targetedMasking_AF2_Cav12_G406R_trimmedChannel.ipynb) |
| [`targetedMasking_AF2_Nav15_QQQ_fullChannel.ipynb`](targetedMasking_AF2_Nav15_QQQ_fullChannel.ipynb) | Na<sub>V</sub>1.5 IFM→QQQ (`1,572 aa`, 4-domain) | **`Q1169–Q1171` at `100%`** (green) + `190` sites at `50%` (blue) (`1` model/branch, fast kernels; ~8 min on L4) | [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/adrishg/targetedMasking/blob/main/targetedMasking_AF2_Nav15_QQQ_fullChannel.ipynb) |

<p align="center">
  <img src="assets/walkthrough_full_channel_mutants.png" alt="Full-channel mutant targeted masking examples: CaV1.2 G406R (1,685 aa) and NaV1.5 IFM->QQQ (1,572 aa)" width="100%">
</p>

*Full-channel Colab outputs (`L4` GPU, `num_models = 1`, `use_fast_kernels = True`), following the Figure 1B color scheme: **mutated/`100%`-masked residues** in **green** (with sidechain sticks and 3D labels), **`50%` targeted-masked regions** in **blue**, and **mutant unmasked scaffold / vanilla mutant control** in **cool slate-grey**. See [`docs/WALKTHROUGH.md`](docs/WALKTHROUGH.md) for the complete step-by-step tutorial.*

Open any of the notebooks in Google Colab, select a GPU runtime (`T4` for small domains; `L4` or `A100` for full channels `>1,200 aa`), and use `Runtime → Run all`. The notebook:

1. generates the standard ColabFold MSA and runs the **vanilla** prediction;
2. builds a **targeted-masked** copy of the same MSA. You choose positions in two fields:
   - `percent_mask_positions`: masked at the percentage set by the **`mask_percent` slider** (0–100%, default **50%**, shown in **blue**);
   - `full_mask_positions`: always masked at 100% (e.g. mutation sites, shown distinctly in **green**);
3. previews the masked residues on the sequence and shows real masked homolog rows around the target/mutation site, with the requested and achieved masking percentage;
4. runs the targeted-masked prediction with matched model settings (supporting `use_fast_kernels = True` and selectable `num_models` for fast full-channel pilots);
5. compares both runs after superposing on **confident unmasked scaffold residues (`pLDDT ≥ 70`)**—reporting scaffold pLDDT, scaffold Cα RMSD, masked-region Cα RMSD, and mutant-site Cα RMSD—and renders a **mutant-aware 3D overlay** (with a one-click `camera_focus` zoom onto the mutation pocket and optional hiding of disordered `pLDDT < 50` loops) plus side-by-side MSA coverage, pLDDT, and PAE plots.

**Scanning percentages.** Move the slider and re-run only *Targeted masking settings* and *Run prediction*.
The vanilla run is reused, and each setting is saved in its own folder (`JOBNAME/targeted_masked_50pct_seed7/`),
together with a `masking_report.json`.

For complexes, `mask_chain` selects a unique chain (A = first unique sequence, B = second, ...).
In a homomer all copies share one alignment, so every copy is masked. Masking uses `X` only, and
the notebook stops if the masked A3M fails verification. The notebook's masking code produces output
byte-identical to `scripts/targetedMasking.py` for the same positions, percentage and seed.

Define mutation sites and dynamic regions using 1-based, chain-local residue positions. Run the
vanilla and targeted-masked branches with the same seeds, model configuration, recycle settings, and
other sampling parameters whenever a controlled comparison is required. The Colab run is a quick
preview (5 models). The manuscript ensembles used 500 models per condition and 10 recycles with LocalColabFold.

### Command-line A3M masking

```bash
# Mutation site fully masked + a dynamic region masked at 50% (the manuscript setting)
python scripts/targetedMasking.py \
  --input-a3m input.a3m \
  --output-a3m masked.a3m \
  --mask A:405 \
  --stochastic-mask A:390-420 \
  --channel-mask-percent 0.5 \
  --seed 7
```

Legacy spellings from the original multimer script still work
(`--mask-chain A --mutant-ranges 10,25,42-48 --channel-masking 90-120`).

Input assumptions:

- `--multimer-fasta` is optional; it checks the A3M against chains separated with `:`, for example `CHAIN_A:CHAIN_B`;
- `--mask-chain` names a unique chain in the A3M (A = first unique sequence); for a homomer add `--all-copies`;
- residue positions are 1-based and chain-local;
- lowercase A3M insertions and gaps do not count toward query residue numbering;
- the first A3M sequence is preserved as the query;
- targeted positions are masked in homologous rows, not deleted from the alignment.

### Deterministic versus stochastic masking

`--mask` and `--mutant-ranges` are deterministic: every eligible uppercase
homolog residue at the requested alignment positions is replaced with `X`.
`--stochastic-mask` (or the legacy `--channel-masking`) adds random masking
within the requested positions. `--channel-mask-percent` is a probability for
each eligible homolog residue, independently; it is **not** a selection of that
percentage of complete alignment columns. For example:

```bash
python scripts/targetedMasking.py \
  --input-a3m input.a3m --output-a3m masked.a3m \
  --stochastic-mask A:90-120 \
  --channel-mask-percent 0.35 --seed 7
```

This gives each eligible residue in columns 90--120 a 35% chance of becoming
`X`, so one column can contain a mixture of masked and unmasked homologs. The
number masked is therefore approximate, not an exact quota. Use a fraction
between `0` and `1` (`0.35` means 35%, not `35`). Query/protected rows are not
masked; gaps remain `-`; lowercase insertions remain unchanged and do not
advance the alignment-column counter. If the intended experiment is to choose
35% of the columns and mask every eligible homolog residue in each chosen
column, that is a different column-level procedure and is not what this flag
currently does.

## Choosing a masking experiment

A useful masking experiment should begin with a defined question:

- Which site or region is expected to be conformationally variable?
- What structural coordinate will report that variability?
- Which experimental structures define relevant reference geometries?
- What unmasked regions must remain stable for the model to be considered valid?

The masked region should be no broader than the hypothesis requires. Compare multiple mask definitions
when possible, and retain a vanilla control generated from the same starting MSA.

## Validation

At minimum, evaluate:

1. convergence across recycles and seeds;
2. global fold and domain integrity;
3. local distributions at the masked region;
4. control regions outside the mask;
5. overlap with coordinate-matched experimental structures;
6. whether apparent broadening represents reproducible clusters rather than isolated failures.

The [vgic_mutants](https://github.com/adrishg/vgic_mutants) analysis provides concrete examples of this
validation strategy, including extra pore-integrity checks for tetrameric Kv2.1 and IFM-latch
coordinates for Nav1.5.

## Development

The standalone masking utility uses the Python standard library. Run its regression tests with:

```bash
python -m unittest
```

## Citation

If you use this repository, please cite:

Hernandez-Gonzalez A, Lopez-Mateos D, Harris B, Narang K, Siritanapivat A, Temple Lang D, Yarov-Yarovoy V.
*Targeted multiple sequence alignment masking reshapes structural sampling in mutant voltage-gated
ion channels.* Yarov-Yarovoy Lab, University of California, Davis; 2026 (manuscript in preparation).

## Disclaimer

Targeted masking changes the information supplied to AlphaFold2. Resulting models are hypotheses that
must be evaluated with experimental evidence, biophysical reasoning, and appropriate structural
quality control. Masking should not be interpreted as evidence that a predicted state is populated in
cells or accessible under a particular physiological condition.
