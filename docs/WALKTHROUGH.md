# End-to-End Walkthrough: From Single Domain to Full-Length Mutant Ion Channels

This walkthrough shows how to run, visualize, and interpret **Targeted MSA Masking** in Google Colab—starting from a fast single-domain check and scaling up to **full four-domain mutant voltage-gated ion channels** (**Ca<sub>V</sub>1.2 G406R** and **Na<sub>V</sub>1.5 IFM→QQQ**).

---

## Pre-loaded Colab notebooks (view on GitHub or run in 1 click)

All three notebooks in this repository are committed **pre-executed ("pre-loaded")** with real GPU outputs. You can open any notebook directly on GitHub to inspect the sequence preview, masked MSA rows, RMSD/pLDDT summary table, 3D overlay snapshot, and side-by-side plots—or click **Open in Colab** to re-run or modify it on your own sequence.

| Example | Construct & Mask Design | Typical Colab Runtime | GitHub (pre-loaded) | Launch |
|---|---|---|---|---|
| **1. Quick single-domain demo** | **Ca<sub>V</sub>1.2 VSD-II** (`139 aa`) · `36` VSD positions at **50%** (`5` models/branch) | ~8 min on **T4** | [`targetedMasking_AF2_v1_Cav12_vsd2Test.ipynb`](../targetedMasking_AF2_v1_Cav12_vsd2Test.ipynb) | [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/adrishg/targetedMasking/blob/main/targetedMasking_AF2_v1_Cav12_vsd2Test.ipynb) |
| **2. C-terminally trimmed 4-domain mutant** | **Ca<sub>V</sub>1.2 G406R** (`1,685 aa`, Timothy syndrome) · **`R406` at 100%** (green) + `267` VSD/pore positions at **50%** (blue) (`1` model/branch, fast kernels) | ~15–20 min on **L4** *(~6–10 min on A100)* | [`targetedMasking_AF2_Cav12_G406R_trimmedChannel.ipynb`](../targetedMasking_AF2_Cav12_G406R_trimmedChannel.ipynb) | [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/adrishg/targetedMasking/blob/main/targetedMasking_AF2_Cav12_G406R_trimmedChannel.ipynb) |
| **3. Full 4-domain motif mutant** | **Na<sub>V</sub>1.5 IFM→QQQ** (`1,572 aa`, inactivation latch) · **`Q1169–Q1171` at 100%** (green) + `190` `nav15_v2` positions at **50%** (blue) (`1` model/branch, fast kernels) | ~8 min on **L4** | [`targetedMasking_AF2_Nav15_QQQ_fullChannel.ipynb`](../targetedMasking_AF2_Nav15_QQQ_fullChannel.ipynb) | [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/adrishg/targetedMasking/blob/main/targetedMasking_AF2_Nav15_QQQ_fullChannel.ipynb) |

<p align="center">
  <img src="../assets/walkthrough_full_channel_mutants.png" alt="Full-channel mutant targeted masking walkthrough: CaV1.2 G406R (1,685 aa) and NaV1.5 IFM->QQQ (1,572 aa) 3D overlays, zoomed mutant pockets, and per-residue C-alpha shift profiles" width="100%">
</p>

*Full-channel targeted masking on Google Colab (`L4` GPU, `num_models = 1`, `use_fast_kernels = True`). **(A–C)** C-terminally trimmed **Ca<sub>V</sub>1.2 G406R** (`1,685 aa`): the unmasked transmembrane scaffold stays intact (`0.90 Å` across `871` confident residues, `pLDDT ≥ 70`), while `100%` masking at `R406` (green) + `50%` masking across gating helices (blue) allows local `R406` guanidinium (`1.34 Å`) and `DIV-S6` (`2.95 Å`) rearrangements. **(D–F)** Four-domain **Na<sub>V</sub>1.5 IFM→QQQ** (`1,572 aa`): the transmembrane scaffold is preserved (`0.99 Å` across `965` confident residues) while the DIII–DIV `Q1169–Q1171` motif shifts by `3.12 Å`.*

---

## Step 1 · Choose your construct and fast GPU settings

1. **Trim long unstructured tails when testing full channels in Colab:**
   - Full-length human Ca<sub>V</sub>1.2 α<sub>1C</sub> (`2,221 aa`) carries a `~535-aa` disordered C-terminal tail that consumes GPU memory without adding transmembrane fold constraints. Using the **C-terminally trimmed `1,685-aa` construct** retains all four homologous repeats (`DI–DIV`: VSDs I–IV, S4–S5 linkers, selectivity filter, and S6 gate) while fitting comfortably on a single Colab Pro/Pro+ **L4 (22.5 GB)** or **A100 (40/80 GB)** GPU.
2. **Recommended Colab pilot settings for full channels (`>1,200 aa`):**
   - **GPU:** `Runtime → Change runtime type` → **L4 GPU** or **A100 GPU**.
   - **`use_fast_kernels = True`** *(default in Advanced settings)*: enables ColabFold 1.6.3 fused CUDA attention/projection kernels.
   - **`num_models = 1` or `2`** *(in Advanced settings)*: runs 1–2 AlphaFold2 parameter sets per branch for a rapid interactive comparison (~8–20 min total for both vanilla and masked predictions), before committing to all `5` models or multi-seed ensembles.
   - **`num_recycles = "3"`** for quick interactive tests, or **`"10"`** to match the manuscript ensemble protocol.

---

## Step 2 · Combine percentage regional masking with 100% mutant-site masking

In the **Targeted masking settings + preview** cell, targeted masking separates two complementary roles using the exact color language of **Figure 1**:

1. **`percent_mask_positions` + `mask_percent` slider (`0–100%`, default `50%`, shown in blue):**
   - Applied to regions expected to flex or couple to gating (voltage-sensor S4 helices, S4–S5 linkers, S6 intracellular gate).
   - At **`50%`**, each eligible uppercase homolog residue in those columns independently has a `50%` probability of becoming `X`. Roughly half of the evolutionary signal remains in every column, softening local coevolutionary locks without collapsing the global fold.
2. **`full_mask_positions` (always `100%`, shown in green):**
   - Applied to the **mutated residue(s)**—for example, `406` (`G406R` in Ca<sub>V</sub>1.2) or `1169-1171` (`IFM→QQQ` in Na<sub>V</sub>1.5).
   - Because natural homologs overwhelmingly carry the wild-type residue (`G` at Ca<sub>V</sub>1.2 406; `I/F/M` at Na<sub>V</sub>1.5 1169–1171), `100%` masking removes the contradictory wild-type column constraint at the substitution site while keeping the mutant residue intact in the query row.

> **Always check the interactive preview before running:**
> The cell renders your query sequence with **green tiles** on `100%` mutant sites and **blue tiles** on `%`-masked sites (hover any tile to confirm its 1-based chain-local residue number), followed by an alignment window around the mutation site showing real masked homolog rows and the exact requested vs. achieved percentage (e.g., `49.99%` across `22,809` homologs in Ca<sub>V</sub>1.2 G406R; `50.02%` across `22,030` homologs in Na<sub>V</sub>1.5 QQQ; `0` off-target changes).

---

## Step 3 · Run matched Vanilla vs. Targeted-Masked predictions (and scan percentages)

Clicking `Runtime → Run all` executes a strictly matched experiment:

1. **Vanilla control (`JOBNAME/vanilla/`):** runs standard ColabFold first and saves the unmasked MMseqs2 `.a3m`.
2. **Verified A3M masking:** creates `JOBNAME.targeted_masked_50pct_seed7.a3m` from that exact MSA, re-reads both files independently to verify gap/insertion preservation and zero off-target edits, and writes `masking_report.json`.
3. **Targeted-masked run (`JOBNAME/targeted_masked_50pct_seed7/`):** runs AlphaFold2 with identical model type, recycles, seed, and template settings.

**Scanning different percentages (`25%`, `50%`, `75%`):**
Once the vanilla run exists, drag the **`mask_percent` slider** to a new percentage (or change `random_seed_for_masking`) and re-run only **Targeted masking settings** and **Run prediction**. With `reuse_vanilla_if_available = True`, the vanilla control is reused automatically and each new setting is archived in its own folder (`targeted_masked_25pct_seed7/`, `targeted_masked_75pct_seed7/`, etc.).

---

## Step 4 · Visualize the mutant site and interpret full-channel metrics

### 1. Confident-scaffold superposition (`Compare vanilla vs targeted-masked`)

Full-length multi-domain channels contain long disordered interdomain linkers (`pLDDT < 70`, such as the DI–DII and DII–DIII cytoplasmic loops in Na<sub>V</sub>1.5 and Ca<sub>V</sub>1.2) whose random orientations would artificially inflate whole-protein RMSD. The comparison cell therefore superposes every model onto **vanilla rank 1** using only **confident unmasked scaffold residues (`pLDDT ≥ 70`)**:

| Pre-loaded Colab Run | MSA Rows | Achieved % | Confident Unmasked Scaffold (`pLDDT ≥ 70`) | Scaffold pLDDT (Van → Mask) | Scaffold Cα RMSD | Masked-Region Cα RMSD | Mutant (`100%`) Site Shift |
|---|---:|---:|---:|---|---:|---:|---|
| **Ca<sub>V</sub>1.2 VSD-II** (`139 aa`, rank 1) | `10,325` | `50.08%` | `94` residues | `82.1 → 80.2` | `1.84 Å` | `1.55 Å` | *(no mutation)* |
| **Ca<sub>V</sub>1.2 G406R** (`1,685 aa`, rank 1) | `22,811` | `49.99%` | `871` residues | `82.0 → 81.5` | **`0.90 Å`** | **`0.94 Å`** *(up to `2.95 Å` DIV-S6)* | `0.30 Å` Cα · **`1.34 Å` `R406` `NH2` sidechain** |
| **Na<sub>V</sub>1.5 IFM→QQQ** (`1,572 aa`, rank 1) | `22,032` | `50.02%` | `965` residues | `83.1 → 82.3` | **`0.99 Å`** | **`1.26 Å`** | **`3.12 Å` Cα (`Q1169–Q1171`)** |

Notice the biophysical distinction between the two mutant classes:
- **Intra-helical point mutant (`CaV1.2 G406R`):** `R406` sits inside the DI-S6 α-helix, so its backbone `Cα` remains helical (`0.30 Å`), while its bulky positively charged guanidinium group (`NH1/NH2`, `1.34 Å`) and the opposing `DIV-S6` / VSD gating segments (`2.5–4.8 Å`) adjust locally.
- **Motif / latch mutant (`NaV1.5 IFM→QQQ`):** masking the fast-inactivation motif and its receptor helices releases the DIII–DIV linker directly (`3.12 Å` `Cα` shift at `Q1169–Q1171`) while keeping the four transmembrane domains aligned within `0.99 Å`.

### 2. Mutant-aware 3D viewer (`Display 3D structure`)

In Google Colab, the interactive `py3Dmol` viewer matches the **Figure 1B** palette automatically:
- **Warm beige (`#cfc8b8` / `#e5dec9`)** for **WT** runs, or **cool slate-grey (`#94a3b8` / `#cbd5e1`)** for **mutant** runs: Vanilla rank 1 control and unmasked scaffold (with the vanilla mutant sidechain in **dark slate** sticks/sphere).
- **Blue cartoon (`#2563eb`):** Percentage-masked gating/VSD regions (`percent_mask_positions`).
- **Vivid green sphere + sidechain sticks + floating 3D label (`#16a34a`, e.g. `R406 (100% mask)`):** Mutated / `100%`-masked residue(s) (`full_mask_positions`).
- **Helpful controls for full channels:**
  - Switch **`camera_focus`** to **`"zoom on mutant / full-mask site"`** to jump straight into the `R406` or `Q1169–Q1171` pocket.
  - Enable **`hide_low_plddt_loops = True`** to hide unstructured cytoplasmic loops (`pLDDT < 50`) so all four transmembrane repeats (`DI–DIV`) are unobstructed.

### 3. Side-by-side MSA coverage, pLDDT, and PAE plots

- **MSA coverage:** Because targeted masking replaces homolog letters with **`X`** rather than deletion gaps (`-`), the **black non-gap coverage curve remains unchanged**, while **sequence identity to the query** (colorbar) drops specifically across masked columns.
- **4-domain PAE:** Verify that the four transmembrane domain blocks remain blue (low inter-residue alignment error) and comparable to the vanilla control—confirming that local masking did not destabilize global domain assembly.

---

## Step 5 · Scale up from a Colab preview to production ensembles

A single Colab run (`1–5` models) is a fast hypothesis check and visual preview. To generate statistically powered ensembles (`100` seeds × `5` models = `500` structures per cohort at `10` recycles, followed by Amber relaxation and convergence filtering as in the manuscript), mask the saved `.a3m` alignment with the verified standalone CLI (which produces output **byte-for-byte identical** to the Colab notebook):

```bash
# Example 1: C-terminally trimmed CaV1.2 G406R (1,685 aa) — R406 at 100% + 267 VSD/pore sites at 50%
python scripts/targetedMasking.py \
  --input-a3m cav12_g406r_vanilla.a3m \
  --output-a3m cav12_g406r_masked_50pct.a3m \
  --mask A:406 \
  --stochastic-mask A:127,160,163,173,199,213,235-287,401-405,407-412,557,570,594,602,607,617-671,750,753,755,757,937,947,993,1013-1068,1181,1185,1187,1189,1242,1275,1285,1301,1307,1317,1369-1426,1519,1521-1522,1524,1527,1533 \
  --channel-mask-percent 0.5 \
  --seed 7

# Example 2: NaV1.5 IFM->QQQ (1,572 aa) — Q1169-Q1171 at 100% + 190 nav15_v2 sites at 50%
python scripts/targetedMasking.py \
  --input-a3m nav15_qqq_vanilla.a3m \
  --output-a3m nav15_qqq_masked_v2_50pct.a3m \
  --mask A:1169-1171 \
  --stochastic-mask A:159,162,165,172,198,209,220,223,226,229,231-239,246-257,267-270,370-376,407-419,524,541,550-551,554,557,560,564,567,571,586,589,599,612,615,618,621,624-630,640-649,660-663,701-707,736-748,887,892,909,914-915,924,927,930,934,937,941,959,964,984,987,990,993,996,999-1002,1100-1106,1147-1157,1164-1168,1172-1176,1215,1232,1234,1248,1251,1255,1258,1262,1276,1279,1294,1307,1310,1313,1316,1319,1358-1361,1392-1398 \
  --channel-mask-percent 0.5 \
  --seed 7
```

See [`docs/ROBUST_A3M_MASKING.md`](ROBUST_A3M_MASKING.md) for compact homotetramers (`--all-copies`, e.g. **K<sub>V</sub>2.1**) and heteromeric complexes, and [`adrishg/vgic_mutants`](https://github.com/adrishg/vgic_mutants) for downstream ensemble QC, relaxation, and statistical workflows.
