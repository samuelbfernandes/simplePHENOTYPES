## PRIORITY — bug from the PH plant-height project (2026-11-30): `filter_geno(indep_pairwise =)` runs out of memory on real chromosomes

- [ ] **LD pruning builds a full marker x marker matrix per chromosome.** `.ld_sweep()` (`R/qc_filter_geno.R:524`)
      computes `gmat <- dose_chr %*% t(dose_chr)` (line 556), then `covm`, `vrm`, `r2m`, `cmat` and `abs_r`, each
      n x n for the whole chromosome; the NA path (line 567) does the same with `cor(t(dose_chr))`. Memory is
      O(n^2) per chromosome, although `--indep-pairwise W S r2` only ever compares markers inside one window.
      - Evidence: PH job 257949 (AHPCC, simplePHENOTYPES 2.0.0.9003), sorghum WEST 842 lines,
        `filter_geno(g, indep_pairwise = c(50, 10, 0.9), code_as = "-101")` on Chr01 (319,904 MAC 20 markers):
        `Error: cannot allocate vector of size 762.5 Gb` (= 319,904^2 x 8 bytes) after 25 min. Every sorghum
        chromosome has 170-320k markers; maize US-NAM chromosomes fail the same way. A chromosome of n markers
        needs about 6 x 8 n^2 bytes, so the function only works below ~20-30k markers per chromosome.
      - Fix: compute r (and r2) only for the pairs inside the current window, as PLINK does: per window, take
        `dose_chr[idx, ]` (window rows only), centre and scale, and form the window x window correlation
        (`tcrossprod`), or a banded store of width `window`. `cor_sub()`, the VIF path and kb windows must read
        from that store. Keep results identical to the current code (and to PLINK 1.9 `--indep-pairwise` on
        complete calls): add a test that compares the new and old functions on a small chromosome, including
        NA calls, monomorphic markers, kb windows and `indep_pairphase`/`indep`; and a memory test (e.g. 200k
        markers x 100 lines must finish in well under 1 GB).
      - Blocks: PH `prep_genotypes()` (genotype prep with simplePHENOTYPES only, SPEC-scripts D3') and its
        comparison with the old PLINK prep (`setup/compare_genotype_prep.R`).
## Open from the fit_rrblup() Codex review (2026-11-30, not part of SPEC-0035)

- [ ] **Export staging limits (review 2026-12-01, `R/io_write.R` `.stage_dir()`; documented, not fixed).**
      Staged export refuses group- and world-writable destination directories, and removes its chmod by path. Still open:
      (a) ACL grants on the destination can allow stage replacement; the mode bits do not show them.
      (b) writable ancestor directories can redirect a write (`shared` 0777 over `out` 0755 accepts `out`).
      (c) umask 0100 or 0400 passes the write-only check; the stage can be unsearchable or unreadable, and a backup can stay.
      Fix (c) by checking read, write and execute on the stage. Fix (a) and (b) by checking ACLs and ancestors, or by
      staging only in directories the user controls.
- [ ] **Codex defect O1 (pre-existing, found 2026-12-01): epistasis cancellation silently drops genetic variance.**
      `simulate_transcriptome()` (R/transcriptome_simulate.R:572–578) replaces the genetic component with zero when
      `sd(G0) <= 1e-9`, with no fallback or warning. Repro: two collinear markers, `epistasis = 0.5`, `h2 = 0.6`:
      `Var(genetic_expression) = 0`, no warning; `epistasis` 0.49 or 0.51 gives 0.6. Fix: explicit handling or a rejection.
- [ ] **Codex defect O2 (pre-existing, found 2026-12-01): LD-dependent bias in mimic co-expression calibration.**
      Partly fixed 2026-12-02 on `mac/covariance-kappa` (PR #42; Codex review 2026-12-03 BLOCK O1 zero-genetic genes
      on the wrong scale, O2 NEWS overclaimed an unchanged RNG stream under Box-Muller; both fixed; round 2 AGREE,
      `dev/.audit/transcripts/review-20261203-pr42-r{1,2}.md` in the main checkout, untracked): for `n_factors = 1` the genetic term is the within-module covariance the
      generator realizes (`.tx_kappa_fit()`, pass 1 of the generator), not the no-LD closed form. Identical-marker
      reproducer (true 0.30): 0.51 -> 0.30. Downward counterexample (cor(c, t) = -0.5, cor(c, c) = 0.25, h2 = 0.5,
      omega = 0.2): closed form 0.25 -> 0.30 (`tests/testthat/test-transcriptome-kappa-ld.R`). Open: a standard error for
      `kappa`; when the residual share is below `2 sqrt(2/n)/T` (heuristic guard), `kappa` is set to 0. For `n_factors > 1` the
      input's `r_w` uses the spiked inversion, which strong cis/trans LD can bias (open; the Q = 1 path is membership-free).
      Review record:
      `dev/.audit/transcripts/review-20261201-172648.md` (untracked in git).

- [x] **Done 2026-12-01 (3e861e2): per-gene `omega` passed and used. Reviews: the in-session Codex review of 3e861e2
      (2026-12-01) returned THEORY FAIL (BLOCK) on two pre-existing defects, not on the per-gene change (O1: epistasis cancellation
      zeroes genetic variance silently; O2: the kappa formula ignores cis/trans LD normalisation; both logged on
      `mac/todo-open-items-9ab5c7`); the second-model review of the diff returned PASS (reported by the TODO-list session,
      not re-run here). Caveats: the estimator is an approximation, and the `"beta"` path plugs in the expected omega (0.25).
      Test gap: the caller test ("mimic mode passes per-gene cis_fraction") does not catch a regression to the old scalar
      `mean(omega)` call (it passed on the pre-fix code); only the estimator test does.**
      `.tx_estimate_kappa()` (R/transcriptome_mimic.R) applied the genetic trans correction with the *mean* cis fraction,
      `mean(sqrt(h2 (1 - mean(omega))))^2`, where its own documentation has the per-gene
      `mean(sqrt(h2 (1 - omega)))^2`; the caller averages `cis_fraction` before passing it. Example: `h2 = 0.5`,
      `omega = rep(0:1, 20)` subtracts 0.25 instead of 0.125 (kappa 0.182 vs 0.432). Needs a decision (pass per-gene
      `omega`, or restrict to a scalar cis fraction and say so) and a Codex theory review.
## PRIORITY — bug from the PH plant-height project (2026-11-30): `filter_geno(indep_pairwise =)` runs out of memory on real chromosomes

- [ ] **LD pruning builds a full marker x marker matrix per chromosome.** `.ld_sweep()` (`R/qc_filter_geno.R:524`)
      computes `gmat <- dose_chr %*% t(dose_chr)` (line 556), then `covm`, `vrm`, `r2m`, `cmat` and `abs_r`, each
      n x n for the whole chromosome; the NA path (line 567) does the same with `cor(t(dose_chr))`. Memory is
      O(n^2) per chromosome, although `--indep-pairwise W S r2` only ever compares markers inside one window.
      - Evidence: PH job 257949 (AHPCC, simplePHENOTYPES 2.0.0.9003), sorghum WEST 842 lines,
        `filter_geno(g, indep_pairwise = c(50, 10, 0.9), code_as = "-101")` on Chr01 (319,904 MAC 20 markers):
        `Error: cannot allocate vector of size 762.5 Gb` (= 319,904^2 x 8 bytes) after 25 min. Every sorghum
        chromosome has 170-320k markers; maize US-NAM chromosomes fail the same way. A chromosome of n markers
        needs about 6 x 8 n^2 bytes, so the function only works below ~20-30k markers per chromosome.
      - Fix: compute r (and r2) only for the pairs inside the current window, as PLINK does: per window, take
        `dose_chr[idx, ]` (window rows only), centre and scale, and form the window x window correlation
        (`tcrossprod`), or a banded store of width `window`. `cor_sub()`, the VIF path and kb windows must read
        from that store. Keep results identical to the current code (and to PLINK 1.9 `--indep-pairwise` on
        complete calls): add a test that compares the new and old functions on a small chromosome, including
        NA calls, monomorphic markers, kb windows and `indep_pairphase`/`indep`; and a memory test (e.g. 200k
        markers x 100 lines must finish in well under 1 GB).
      - Blocks: PH `prep_genotypes()` (genotype prep with simplePHENOTYPES only, SPEC-scripts D3') and its
        comparison with the old PLINK prep (`setup/compare_genotype_prep.R`).


## PRIORITY — requests from breedingDesigner SPEC-0035 (2026-11-22): Program 4 performance & memory parity with AlphaSimR

Evidence from the 100-replicate Bančič Program 4 (Figure 6) AHPCC benchmark (`10 chr × 1,400 loci = 14,000` loci, `10,000` DH/year, `1,120 × 4,000` SNP training set, 40 years × 3 scenarios, single-threaded MKL BLAS):
- `BD + AlphaSimR`: mean **`131.9 s`/rep**, `MaxRSS = 0.78 GB` (`10,000` DH object = `34.5 MB`).
- `BD + simplePHENOTYPES`: mean **`1012.6 s`/rep** (~7.7× slower), `MaxRSS = 11.3 GB` (`10,000` DH object = `1,076 MB`, 31× larger; multi-worker memory-bandwidth contention on 10 cores/node).

**Tier 1 — Quick wins (no storage redesign; ~3–4× faster, ~5× less peak RAM):**
- [x] **1. Subset loci before materializing dosages (`dosages(pop, loci = ...)` and single-pass `phenotype_value()`).**
      Currently `dosages(pop)[snp_chip, ]`, `additive_value()`, and `gxe_value()` materialize the full `14,000 × 10,000` `double` dosage matrix (`1.12 GB`) before subsetting — and `phenotype_value()` with `gxe` does it **twice** (`2.42 s` vs. AlphaSimR `0.00 s`; `.sp_gv()` `0.95 s`; `set_ebv()` `~1.5 s`). Add a `loci` argument to `dosages()` and index `cis[idx, ] + trans[idx, ] - 1L` directly on the requested rows, computing additive + G×E scores in a single pass.
      *Done 2026-11-30: `dosages(loci =)`; the four scorers read only the causal rows, once (10,000 × 14,000: `phenotype_value(gxe =)` 0.88 s → 0.14 s, identical values).*
- [x] **2. Vectorized multi-parent `double_haploid(pop, n = ...)` in Rust.**
      Currently `double_haploid()` requires a single-individual `parent`, forcing callers (`breedingDesigner:::.each_progeny()`) to loop 100× in R (`1.21 s`, `1.36 GB` list) and pool with `do.call(c, kids)` (`0.38 s`, `1.08 GB` copy; `2.4 GB` transient peak vs. AlphaSimR `makeDH()` `0.64 s`, `34.5 MB`). Extend the single-call Rust `mate_many_core` path to accept a multi-individual `Population` directly and preallocate one output matrix.
      *Done 2026-11-30: `double_haploid(pop, n)` takes a multi-individual Population and runs the existing batched `mate()` path (identical draws, keys and genotypes to the single-parent loop; no R loop, no `do.call(c, ...)`); 100 × 100 DH on 14,000 loci 1.37 s → 0.97 s. The Rust meiosis dominates what is left, so the remaining gap to AlphaSimR is the Tier-2 storage work.*
- [x] **3. Compiled REML RR-BLUP solver (Rust / BLAS-LAPACK).**
      In the 40 GS years per replicate, R-level `rrBLUP::mixed.solve(y, Z)` on `1,120 × 4,000` SNPs takes `5.81 s`/year (`~232 s`/rep) vs. `AlphaSimR::RRBLUP` `2.97 s`/year (`~120 s`/rep). A compiled REML solver operating directly on the SNP chip dosages (or `K = tcrossprod(X)` via `dsyrk` + `dsyevd`) halves GS fit time.
      *Done 2026-11-30 (DECISION-052): `fit_rrblup(y, Z, X)` in R BLAS/LAPACK (no Rust); 1,120 x 4,000 in ~2.0 s vs `mixed.solve` 6.1 s (reference BLAS, M-series); parity <= 6e-7 relative. Codex theory review owed; BD-side swap of the `mixed.solve` calls not done.*

**Tier 2 — Full AlphaSimR speed & memory parity (`~120–150 s`/rep, `< 1 GB` RAM):**
- [ ] **4. Bit-packed `raw` haplotypes in `Population` (`1 bit`/allele = `2 bits`/diploid locus).**
      Replacing the two 32-bit `integer` matrices `cis` and `trans` (`8 bytes`/locus) with bit-packed `raw` bytes (`0.25 bytes`/locus, 8 loci/byte) shrinks a `10,000 × 14,000` `Population` from **`1,076 MB` → `35 MB`** (32× reduction), eliminating GC stalls and multi-core memory-bandwidth contention. *(An intermediate 1-byte `raw` representation gives a 4× reduction immediately.)*
- [ ] **5. Fused Rust trait & prediction kernels on bit-packed haplotypes.**
      Compute `additive_value()`, `gxe_value()`, `phenotype_value()`, and `X_chip %*% u` directly in Rust over packed haplotype bytes without expanding a dense `double` dosage matrix in R (bringing `phenotype_value()` and EBV prediction from `2.42 s` / `1.5 s` to `< 0.1 s`, matching AlphaSimR).

## PRIORITY — breedingDesigner requests (2026-10-03)

- [x] **Gamma interference as the default** for every function that runs meiosis (`cross`, `selfcross`,
      `double_haploid`, `mate`, `crossbreed` and the schemes that call them), `nu = 2.6`, `p = 0`
      (AlphaSimR's default); Poisson stays available as `interference = "poisson"` with the isqg stream;
      NEWS note that seeded results change. Reason: BD measured +0.31 sigma_A0 (DH gain at cycle 20).
      *Done 2026-10-03 (DECISION-047). Awaiting Codex theory review.*
- [x] **Residual variance rule.** Multi-generation runs set `var_e` once from the base population and
      hold it (h2 changes as V_G changes; AlphaSimR `setPheno(varE =)`); single-population (GWAS) use keeps
      re-fitting to the target h2; explicit interface with a documented default per context.
      *Done 2026-10-03 (DECISION-048): a `Population` carries its trait (set by `select_ind()`, passed on
      by crossing); `simulate_phenotype(refit = NULL)` reuses it (`FALSE`) for such a population, warns when
      a different `h2` is given, and refits (`TRUE`) for marker data or a population without one. Awaiting Codex theory
      review.*
- [x] Codex theory review of DECISION-047/048: scope B (2026-10-03) found the frozen variance budget not
      closing to 1 (fixed: covariance row); epistasis traits are now storable too (base per-locus centers).
      Follow-up review G (2026-10-03): the earlier fixes verified; three findings on the new features fixed
      (variance reports read the liability, thresholding no longer re-realizes, broad- vs narrow-sense
      co-heritability wording); G-04 was Codex-sandbox only.
- [x] DECISION-048 h2 warning: only when the given `h2` differs from the population's (maintainer, 2026-10-03).

## Request from breedingDesigner (2026-10-04): per-stage precision on a stored trait

- [ ] **A per-call residual override with `refit = FALSE`.** Since DECISION-048 a selected
      population carries its trait, so a later phenotyping stage of the same lineage with a
      higher `h2` (a more precise trial: more plots and locations per entry) warns and uses the
      first stage's h2. The genetics must stay fixed, but each stage needs its own precision.
      breedingDesigner now converts a later stage's h2 into entry-mean `reps` on the stored
      trait (`reps = (1 - h2_0) / h2_0 * h2_s / (1 - h2_s)`), which works today. Requested:
      let `simulate_phenotype()` on a population with a trait take the stage's precision
      directly -- e.g. `var_e =` (the stage's residual variance on the base phenotypic scale)
      or `h2 =` read as the stage's entry-mean heritability in the base population -- while
      keeping the stored loci, effects and genetic scale (no refit). `refit = TRUE` stays the
      single-stage path (maintainer, 2026-10-04). Found by breedingDesigner's suite against
      2.0.0.9003: five shipped multi-stage templates hit the warning (38 times).

## PRIORITY — open follow-ups from the 2026-10-02 session

- [x] **Codex review, O1–O3 (`ld` fixed QTNs).** Findings were produced against branch `feat/qtn-passthrough-and-export` (worktree `.claude/worktrees/kind-shamir-c7d1df`, commit 557d7cc + 66af52d/ca8969d/2cc9728), not this branch. Fix there (or after merge): fixed linked pairs must have r2 > 0 and honor the window; normalize `ld_type` abbreviations once (`"i"` currently behaves as direct for fixed QTNs; `.check_arch_args()` validates but does not store the normalized value, L563-564); reserve a prior layer's `ld$cause` so a later layer never draws it as a QTN. Not reproducible on `feat/graph-followups`.
      *Done 2026-10-03: O1 out-of-window / r2 = 0 pairs are an error; O2 ld_type normalized once in simulate_phenotype(); O3 .ld_prior_loci() reserves prior indirect causes. Tests in test-qtn-passthrough.R.*
- [x] Re-run the Codex theory review from the main tree (`dev/dual.sh review R/arch_ld.R R/grammar_realize.R R/select_bqp.R R/grammar_complex.R`) so `ld_phase`, `resid_cor` and `method = "bqp"` are covered (the first run hit the wrong worktree and could not see `select_bqp.R`). Needs network outside the Claude sandbox: run from your own terminal.
      *Done 2026-10-03 (scopes A-F in a throwaway worktree): A/B/C/F findings fixed (BQP G = WW'/p, min_gain range, heuristic message, ld_phase wording, frozen budget covariance row, expected combining ability ignores the option, mimic esc*(G+R), DECISION-042 wording); E agreed. Follow-up review G pending.*
- [x] Verify BQP `min_gain` scale: matches Eq. 4 `l_j = R_j s / 100` exactly (equation images, PMC12849579; DECISION-046 updated). Year: online 29 Dec 2025, volume 22 = 2026; kept 2025 (PubMed date).
- [x] Re-diff `NEWS.md` and `docs/DECISIONS.md` before pushing (both were briefly truncated in the working tree by concurrent agents; restored from HEAD).
      *Done 2026-10-03: NEWS complete; DECISIONS had lost DECISION-022 (full text), the DECISION-005 superseded status and the 022 summary row in merge 230e004; restored from 18ca078.*
- [x] `devtools::document()` rewrites `man/*.Rd` with case-variant file names and deletes four legacy `.Rd`; fix the roxygen/collation cause or ignore the variants.
      *Done 2026-10-03: the four legacy Rd files were tracked with capitalized names while roxygen writes lower-case ones (same file on a case-insensitive FS, then deleted as stale); renamed with git mv, document() is now idempotent.*
- [x] Repo cleanup: review and run the proposed `cleanup.sh` (rendered diagram HTML, `_problems`, `.quarto`, `.tmp/`, vignette purl output, `benchmarks/scratch_create_phenotypes_args.R`, stale worktree `dominance-argument-effect-44d5c8`, merged branches). Not executed.
      *Done 2026-10-03: cleanup.sh never existed; wrote dev/cleanup.sh (dry run by default, only ignored render/test artifacts; .tmp evidence untouched); the committed tests/testthat/Rplots.pdf is removed and ignored, and its source (test-adopt-v2-grammar.R, plot() before an error) fixed. The dominance worktree and merged branches were already gone.*
- [x] Decide what to do with the `kind-shamir-c7d1df` worktree and commit the moved `.agents/` + `skills-lock.json` in the `breeding_designer` repo (untracked there).
      *Done 2026-10-03: the worktree was already removed and its evidence copied to the main checkout .tmp/evidence-kind-shamir-c7d1df; breeding_designer .agents/ + skills-lock.json committed (58ec85c) on branch chore/agent-skills-lock (not merged).*
- [x] Full `devtools::test()` before push: last run had 1 failure, `test-as-numeric.R:233` (local-only SNP55K HapMap file with duplicated marker IDs; skips in a clean checkout).
      *Done 2026-10-04: the test now expects the duplicated-ID error on the raw file and compares the
      markers with a unique ID against the NUM reference (passes with the files present).*
- [ ] Push `feat/graph-followups` and open the PR (only with explicit OK).

## PRIORITY — requests from breedingDesigner SPEC-0020 (2026-09-30)

The maintainer's decision (SPEC-0020 R19): the full-size Bančič cross-engine acceptance run
in breedingDesigner waits on item 1. Evidence: `breedingDesigner/docs/validation/
bancic-timing-2026-09-30.md` (one full-size DH cycle: 10,000 DH × 14,000 markers).

- [x] **1. `simulate_phenotype()` deparses the whole population to name it.**
      `R/grammar_simulate_phenotype.R:195`: `geno_name <- deparse(substitute(geno))`. When
      the caller passes the object inline (`do.call(simulate_phenotype, list(geno = pop, …))`,
      as breedingDesigner's `.build_model()` does), `deparse()` renders the entire
      10,000 × 14,000 `Population`: 47 s of a 63 s cycle (Rprof, 72 % of the simplePHENOTYPES
      arm; 60 % of the AlphaSimR arm, which runs the same grammar). Fix:
      `deparse(substitute(geno), nlines = 1)` (or `deparse1(..., collapse = "")` with a width
      cap), plus a test that a large inline `geno` costs milliseconds. Blocking.
      *Done 2026-09-30 (branch `feat/spec0020-engine-requests`): `.geno_label()` bounds the name (symbols and short calls unchanged; a 2000 x 14000 inline Population: 9.2 s -> 0 s); `as_numeric()` uses it too.*
- [x] **2. `double_haploid()` / `cross()` / `selfcross()` per-call cost.** 100 calls of
      `double_haploid(parent, n = 100)` on 14,000 markers take 12.9 s per cycle (AlphaSimR
      `makeDH` 0.3 s): each call serialises both parental haplotypes to bit strings and
      parses the progeny strings back (`cross_mating.R`, `mate_haplotypes_core`). Consider a
      vectorised multi-parent entry point (all parents in one Rust call) or raw-vector I/O.
      *Done 2026-09-30 (DECISION-040): `mate()` runs all plan rows in one Rust call (`mate_many_core`, integer I/O); 100 x `double_haploid(n = 100)` on 14,000 markers 14.1 s -> 2.3 s (6.1x), `mate()` DH plan 6.9x; draw-for-draw identical to the sequential path. `.stable_key()` in `R/cross_pedigree.R` could still be vectorised (~2 ms of ~23 ms per call).*
- [x] 3. Crossover interference model (gamma / count–location with interference; AlphaSimR
      `v`, `p`) as an option of the meiosis core — today Poisson only. Needed for
      like-for-like comparisons with AlphaSimR's default.
      *Done 2026-09-30 (DECISION-041): `interference = NULL` on `cross`/`selfcross`/`double_haploid`/`mate`/`crossbreed`; `list(nu, p)` = two-pathway gamma model, expected chiasma count per Morgan unchanged. Codex round 5: theory passed; `nu` limited to [1, 1e6] (2026-09-30); forwarded by every function that runs meiosis (see Block 3C).*
- [x] 4. Additive-by-environment (G×E) trait layer (AlphaSimR `addTraitAG` semantics) — needed
      to reproduce Bančič Program 4.
      *Done 2026-10-03 (DECISION-049, maintainer chose "implement now"): fixed-scale `gxe_value()` + `phenotype_value(gxe, gxe_intercept, env, var_env)`; exact AlphaSimR parity (`dev/parity-gxe-alphasimr.R`); Codex THEORY: PASS 2026-10-03 (`review-20261003-213756`). Follow-up (not needed by BD): a `gxe()` layer in the variance-partition grammar.*
- [x] 5. Public phased-haplotype constructor (`as_population(haplotypes = …)` or
      `population_from_haplotypes()`) — breedingDesigner currently builds the AlphaSimR
      view by replacing `cis`/`trans` after `as_population()` (documented shim).
      *Done 2026-09-30 (DECISION-039): `population_from_haplotypes()` / `haplotypes()` (markers x individuals; 1 = counted allele, dosage = cis + trans - 1; round trip identical).*
- [x] 6. Entry-mean replication in the grammar (`reps`: residual variance `var_e/reps`,
      AlphaSimR `setPheno(varE, reps)` semantics).
      *Done 2026-09-30 (DECISION-038): `reps` in `simulate_phenotype()` / `complex_phenotypes()`; residual variance `var_e/reps`, `h2` stays single-record; awaiting Codex theory review.*
- [x] 7. `sample_parents()`: keep the source id / slot of each drawn parent as an attribute
      (breedingDesigner recovers it by key today).
      *Done 2026-09-30: `attr(x, "source")` (slot, id, index, name) on `sample_parents()` output; draws unchanged.*
- [x] 8. `select_ind(method = "within_family")`: a per-family count (`n_per_family`) for
      unequal families (today `n` is a total apportioned proportionally).
      *Done 2026-09-30: `select_ind(method = "within_family", n_per_family = )` (one count or a vector named by family; undersized family is an error).*
- [x] 9. Coalescent founders (MaCS-like) natively, so a run does not need AlphaSimR for
      historical-LD founders.
      *Maintainer decision 2026-10-03: build a full MaCS-style (sequential Markov) coalescent natively. Design: `docs/SPEC-coalescent.md`. Phase (a) (Rust SMC' core + PRNG + analytic gates) done, Codex theory items all PASS (review-20261004-165559); phase (b) (no MaCS window by maintainer decision -- AlphaSimR runs MaCS with a 1-base window; rejection re-coalescence sampler (O(log n) + O(1) expected draws); SMC'-vs-SMC two-locus gate; cross-engine evidence vs runMacs) done, Codex genetics PASS (review-20261004-174436; script RNG and complexity wording fixed); phases (c)-(d) done 2026-10-04: exported `founders_coalescent()` (presets, split, inbred, Population), awaiting Codex review.*

<!-- AUDIT:BEGIN -->
## Audit findings — 2026-09-17 (from dev/audit-all.sh, run on v2.0.0)

Transcripts: `dev/.audit/transcripts/audit-*-20260917-141443.md`. All 279 test
contexts pass after the fixes below (`devtools::test()` green).

**Fixed (verified with executed R):**
- [x] grammar V2 — `complex_phenotypes()` used `.genetic_matrix` not `.genetic_value_matrix`, dropping transcriptome-mediated genetic value (false "no genetic variation" error).
- [x] grammar V4 — dominance/`d`-epistasis on a *partially* hetless set: error only when the whole set is dead, else warn (was silently inert).
- [x] grammar V1 / Q2 "keep + clarify docs" — transcriptome `prop` is intentionally outside the marker h2 budget; `h2` param docs clarified.
- [x] effects-arch O1 — single shared pleiotropic QTN can't realize an intermediate `cor` (always ±1): now warns.
- [x] effects-arch O3 — `cor = 0` against a zero-variance trait is undefined (NA), not 0: now warns.
- [x] crossing O1 — `.as_founder_pop()` ignored `ind_idx`, so schemes reintroduced excluded individuals: now subsets.
- [x] crossing O2 — `recurrent_selection()` doc said "mating chain" but code samples independent random pairs (DECISION-015): doc corrected.
- [x] rust-core O1 — `as_numeric()` treated an in-memory character *matrix* as a file path: now distinguishes by `dim`.
- [x] io-formats O2 — multiallelic calls silently collapsed to biallelic (table + VCF): now set to NA with a message/warning. (Also fixed a latent `.het_to_letters()` crash on homozygote letters.)
- [x] io-formats O3 — empty VCF metadata column classified as a sample (`all(grepl(...,character(0)))` vacuous TRUE): now requires a real GT value.
- [x] io-formats O4 — variant-window LD pruning was a no-op on all-NA-chr data (`which(chr==NA)`): now groups NA-chr markers.
- [x] io-formats V2 — transcriptome `var_explained` was nominal component variance, not a fraction of realized V_P like marker rows: now divides by `var_p`.

**Not bugs (UNVERIFIABLE citation-page checks; implementations verified vs source/PLINK):**
grammar C3, effects-arch C3, crossing C3, io-formats O5.

**Design decision (Q1 = "extend control to non-additive") — DONE 2026-09-25:**
- [x] **Extend genetic-correlation control (`cor` / pleiotropy / LD architecture) to dominance and epistasis layers** — DECISION-023, `docs/SPEC-nonadditive-correlation.md`. Per-component PleioArch covariance; every component targets `cor` (realized correlation converges as units and individuals grow, given approximate linkage equilibrium), and the *total* targets `cor` for proportional (e.g. scalar) per-trait `prop`, else a warning gives its attenuated large-sample target (18/18 acceptance cells; additive/independent/ld bit-identical; independent review findings over five rounds fixed). Closes grammar P1/P4/X1 and effects-arch O2/X1. Tests: `test-nonadditive-cor.R` (fail on old code, pass now).
<!-- AUDIT:END -->


# TODO.md — simplePHENOTYPES v2 Development Checklist

> Track progress here. Update status as you go.
> See docs/NEXT_STEPS.md for rationale; docs/SPEC.md for grammar contracts.
> Start every Claude Code session: `@CLAUDE.md @docs/ARCHITECTURE.md @docs/SPEC.md`

---

## Block 1 — One-time setup
*Do once. ~30 min total. None of this touches the package code.*
*Status checked 2026-09-27 against the repo; the maintainer marked the machine-only items
(VS Code extensions, `GITHUB_TOKEN`) done on 2026-09-28.*

- [x] Save all docs from planning session to project:
  - [x] `CLAUDE.md` → project root (gitignored)
  - [x] `.gitignore` → project root
  - [x] `.Rbuildignore` → project root
  - [x] `docs/ARCHITECTURE.md`
  - [x] `docs/DECISIONS.md`
  - [x] `docs/SPEC.md`
  - [x] `docs/NEXT_STEPS.md`
  - [x] `docs/PROJECT_CONTEXT.md` *(not in the repo)*

- [x] Disable Claude AI attribution globally *(also enforced by `.githooks/commit-msg`
  and the `no-ai-attribution` CI check)*:
  ```bash
  mkdir -p ~/.claude
  # paste settings.json → ~/.claude/settings.json
  ```

- [x] Install VS Code extensions:
  `rust-analyzer`, `R` (Posit), `Claude Code`, `Error Lens`, `Even Better TOML`, `CodeLLDB`

- [x] Add MCP servers (terminal, one-time globally):
  ```bash
  claude mcp add github -- npx -y @modelcontextprotocol/server-github
  claude mcp add filesystem -- npx -y @modelcontextprotocol/server-filesystem ~/projects
  claude mcp add context7 -- npx -y @upstash/context7-mcp
  claude mcp add memory -- npx -y @modelcontextprotocol/server-memory
  claude mcp add git -- npx -y @modelcontextprotocol/server-git
  claude mcp add fetch -- npx -y @modelcontextprotocol/server-fetch
  claude mcp list    # verify
  ```

- [x] Export GitHub token (add to `~/.zshrc` or `~/.bashrc`):
  ```bash
  export GITHUB_TOKEN=ghp_your_existing_token
  ```

- [x] Install spec workflow slash commands (project root, one-time):
  ```bash
  npx @pimzino/claude-code-spec-workflow
  ```

---

## Block 2 — Before writing a single line of new code

- [x] **Capture v1.3.0 reference outputs** ← most important step
  - In a clean R session with simplePHENOTYPES 1.3.0 installed, run each README
    vignette example with `big_add_QTN_effect` removed.
  - Save the selected QTN names AND phenotype values as RDS files.
  - Store under `inst/extdata/v1_3_0_reference/`.
  - These files gate every future release; they must exist before any new code.
  - Claude Code prompt (new session, plan mode):
    > `@CLAUDE.md @docs/SPEC.md`
    > "Write `inst/extdata/v1_3_0_reference/capture_references.R` that installs
    > simplePHENOTYPES 1.3.0, runs each README example with big_add_QTN_effect removed,
    > and saves QTN names and phenotype matrix as RDS per example. Use
    > SNP55K_maize282_maf04. Plan first."

- [x] Run the capture script and verify RDS files exist:
  ```r
  list.files("inst/extdata/v1_3_0_reference/")
  ```

- [x] Commit captured references:
  ```bash
  git add inst/extdata/v1_3_0_reference/
  git commit -m "test: add v1.3.0 frozen reference outputs (big-QTN removed)"
  ```

---

## Block 2B — Build the testing foundation

*The package has no unit tests. Start here before touching grammar or Rust.*
*`as_numeric()` is the right first test: deterministic, already partially written in R,*
*input and output are both known, and it will be the first Rust port.*

### Step 1 — Set up testthat infrastructure
- [x] Add testthat to the package (if `tests/testthat/` does not yet exist):
  ```r
  usethis::use_testthat()
  ```
- [x] Verify the test harness runs (zero tests is fine):
  ```r
  devtools::test()
  ```

### Step 2 — Write the first test: `as_numeric()`
*Deterministic input → deterministic output. This is TDD: write the test first,*
*then the Rust port must pass it. No ambiguity about what "correct" means.*

- [x] Create `tests/testthat/test-as-numeric.R`.
  Include at minimum:
  - A small, hand-checkable example (e.g., 5 markers × 4 individuals; hand-verify
    the -1/0/1 encoding before writing the assertion).
  - The same conversion run through v1.3.0 (or the stored RDS) to assert parity.
  - NA / missing-marker handling.
  - A larger smoke test on `SNP55K_maize282_maf04` asserting output dimensions and
    value range (all values in {-1, 0, 1}).
  - Claude Code prompt:
    > `@CLAUDE.md @R/io_as_numeric.R`
    > "Write tests/testthat/test-as-numeric.R. Include: small hand-verifiable example
    > with expected -1/0/1 matrix written explicitly; NA handling; parity assertion
    > against inst/extdata/v1_3_0_reference/ for the same input. Plan first."

- [x] Make sure the test passes against the current R implementation:
  ```r
  testthat::test_file("tests/testthat/test-as-numeric.R")
  ```

- [x] Commit:
  ```bash
  git commit -m "test: add as_numeric() unit tests — first test in package"
  ```

### Step 3 — Write the v1.3.0 parity test harness
*Now that the reference RDS files exist and testthat is running, wire them up.*

- [x] Create `tests/testthat/test-v130-parity.R`:
  - For each RDS in `inst/extdata/v1_3_0_reference/`:
    load, configure the equivalent new-grammar call, assert identical QTNs and
    identical phenotype values.
  - These will **fail** until the grammar is implemented (Block 3) — that is expected.
    Mark them with `testthat::skip("grammar not yet implemented")` initially so
    `devtools::test()` stays green.
  - Remove the skips one by one as each grammar function is completed.

- [x] Commit:
  ```bash
  git commit -m "test: add v1.3.0 parity harness (skipped until grammar implemented)"
  ```

### Step 4 — Port `as_numeric()` to Rust
*The test already exists. Port, then remove the R fallback and confirm the test still*
*passes. This proves the pattern for every future surgical Rust port.*

- [x] Set up the rextendr scaffold (if `src/rust/` does not yet exist):
  ```r
  rextendr::use_extendr()
  ```
- [x] Implement `as_numeric()` in `src/rust/src/numeric.rs`.
  Claude Code prompt (new session, plan mode):
  > `@CLAUDE.md @docs/ARCHITECTURE.md @R/io_as_numeric.R
  >  @tests/testthat/test-as-numeric.R`
  > "Port R/io_as_numeric.R to src/rust/src/numeric.rs. The Rust output must pass the
  > existing testthat tests exactly. R passes the genotype matrix; Rust returns -1/0/1
  > integers. No RNG — fully deterministic. Plan first."

- [x] Confirm Rust passes the existing test without modification:
  ```r
  testthat::test_file("tests/testthat/test-as-numeric.R")
  ```
- [x] Run full check:
  ```r
  devtools::test()
  rcmdcheck::rcmdcheck()
  ```
- [x] Commit:
  ```bash
  git commit -m "port: as_numeric() to Rust — tests pass"
  ```

### Step 5 — Add a few more deterministic tests before grammar work
*Build a minimal safety net. These don't need to be exhaustive — just enough to*
*catch regressions during the restructure.*

- [x] `test-format-conversion.R` — test HapMap / VCF input parsing (deterministic).
- [x] `test-shim.R` — smoke-test that `create_phenotypes()` still runs without error
  on the SNP55K dataset (not checking values yet — just that it doesn't crash).
- [x] Commit:
  ```bash
  git commit -m "test: add format-conversion and shim smoke tests"
  ```

---

## Block 3 — Grammar implementation
*Only start here after Block 2B is complete and all existing tests are green.*

- [x] **Function inventory** — done 2026-09-28: 274 functions (dead `.causal_loci()`
  removed), table in ARCHITECTURE.md §5.1. Original prompt:
  > `@CLAUDE.md @docs/ARCHITECTURE.md @R/`
  > "Audit every function in R/. For each: name | exported? | has_tests? | new module
  > | Rust candidate | parity-critical. Write table to ARCHITECTURE.md §5. No code."

- [x] Restructure `R/` into modules — implemented as **filename prefixes** in a flat `R/`
  (`grammar_*`, `arch_*`, `effects_*`, `io_*`), because R does not source `R/` subdirs
  (see ARCHITECTURE.md §4).

- [x] Implement grammar functions in R:
  - [x] `simulate_phenotype()` foundation (+ one-call detection folded in)
  - [x] `additive()` layer
  - [x] `dominance()` layer (same_as_add default)
  - [x] `epistasis()` layer (2-way default)
  - [x] `vqtl()` layer (same_as_add default)
  - [x] `complex_phenotypes()`
  - [x] ~~`sim_phenotypes()`~~ dropped — one-call folded into `simulate_phenotype()`
        (DECISION; create_phenotypes() also remains for v1-style one-call).
  - [x] PleioArch pleiotropy engine (`cor` targeted for any number of traits; the
        Cholesky fallback was removed by DECISION-013; see DECISION-023 for what is and
        is not exact).

- [x] Mark `create_phenotypes()` as frozen legacy (superseded `@description` note; no
  lifecycle dependency to avoid an unused-import NOTE). Does NOT delegate (DECISION-008).
- [x] `test-v130-parity.R` repointed at `create_phenotypes()` (regression guard); added
  `test-grammar.R` statistical/structural tests (variance identity, seed invariance,
  realized `cor`, QTN structure, complex weighting) per DECISION-009.

- [x] Capture isqg reference outputs into `inst/extdata/isqg_v1_outputs/` (6 fixtures,
  each storing the drawn randomness alongside isqg's output).
- [x] Port isqg meiosis / cross / DH to Rust (`src/rust/src/meiosis.rs`, `genome.rs`),
  gated by **exact** bit-parity (DECISION-012) in `tests/testthat/test-isqg-parity.R`.
  R draws all randomness; the Rust core never calls an RNG.

- [x] Genetic map: `synthetic_map()` (exported) plus a centromere-suppressed synthetic
  map written into `SNP55K_maize282_maf04$cm`, which was previously logical all-NA.
  Regenerated by `data-raw/make_SNP55K_map.R`.
- [x] Write multi-generation functions: `cross()`, `selfcross()`, `double_haploid()`,
  plus `as_population()` / `dosages()` / `n_individuals()` / `[` / `print` and the
  `.normalize_geno()` hook so `simulate_phenotype()` accepts a `Population` (SPEC §4.1).
- [x] Vignette demonstrating every user-facing function
  (`vignettes/simplePHENOTYPES-v2.Rmd`).

---

## Block 3B — Engine work requested by breedingDesigner

breedingDesigner (BD, `../breeding_designer`) runs every simulation through this package
and must not reimplement genetics, so each item below is blocked on the engine. Refs point
into the BD repo. Methods/theory items need an independent theory review
(`docs/THEORY_REVIEW.md`) before they ship.

**Now — blocking current BD users**
- [x] **Publish the `restructure` engine where users install from.** *Done: merged to
  `master` (all 16 exports below present) and tagged `v2.0.0`; the `restructure`
  branch is deleted. BD-side follow-up: switch `Remotes:` to
  `samuelbfernandes/simplePHENOTYPES@v2.0.0` (or `master`) and pin `(>= 2.0.0)`.* A plain
  `remotes::install_github("samuelbfernandes/simplePHENOTYPES")` (or the released
  version) lacks operators BD dispatches, and runs fail with `'select_ind' is not an
  exported object`. BD needs all of: `as_population`, `cross`, `selfcross`,
  `double_haploid`, `single_seed_descent`, `bulk`, `simulate_phenotype`, `select_ind`,
  `optimum_contribution`, `cross_usefulness`, `recurrent_selection`, `sample_parents`,
  `pedigree`, `n_individuals`, `dosages`, `synthetic_map` (BD `R/run_app.R`
  `engine_required_exports()`; BD pins `simplePHENOTYPES (>= 1.4.0.9002)`,
  `Remotes: samuelbfernandes/simplePHENOTYPES@restructure`). Tag a version when merged.

**Next — methods BD has specced and is waiting on**
- [x] **Marker-assisted backcross: `mabc_select()` + `recurrent_parent_recovery()`**
  *Done (PR #8, `R/select_mabc.R`, `tests/testthat/test-mabc.R`; unselected recovery
  0.5000 / 0.7513 / 0.8719 / 0.9351 at F1–BC3; theory review PASS).*
  (full design in `docs/ROADMAP.md` → "Modern methods — NEXT"; BD
  `docs/reviews/backcross-theory-review.md`, `specs/SPEC-0012`). BD now ships the
  unselected structural backcross and a lineage-level recovery test (BD
  `tests/testthat/test-backcross-recovery.R`: synthetic informative-marker fixture,
  60 lineages, predeclared tolerance, selfing negative control) that can be reused
  to validate the unselected baseline here.
- [x] **Fixed-scale TOTAL genotypic value (additive + dominance) accessor** — *already
  provided by `genotypic_value(x, qtn, a, d)` (`G = A + D`, fixed scale; in the backend
  contract).* Sibling of
  `additive_value()`, with no per-population re-centring/re-scaling. Gates
  heterosis-capturing reciprocal recurrent selection (RRS-1b); until then BD runs an
  additive-only RRS and says so (BD `specs/SPEC-0011`, `R/rrs.R`). Not yet in
  `docs/ROADMAP.md`.
- [x] **Per-trait `effect` list in `additive()`.** *Done (PR #8): `additive(effect =
  list(...))`; re-scoring a frozen pleiotropic template reproduces its values.* Frozen multi-trait architectures with
  different per-trait effects currently need one trait-masked layer per trait in BD
  (BD `specs/SPEC-0002`); a per-trait effect list makes it a single layer.

**Specced in `docs/SPEC-block3b.md` — done (branch `feat/block3b-engine`; every batch
independently theory-reviewed, AGREE)**
Source: BD `docs/BREEDING_METHODS_CATALOG.md` ("Engine:" notes).
- [x] Pedigree in `Population` + mating plans: `parentage()`, `families()`,
  `mating_design()`, `mate()` (DECISION-024/025; F1/F2).
- [x] Combining-ability scorer (GCA / SCA, testcross merit):
  `combining_ability()` (expected + simulated), `template_effects()`,
  `phenotype_value(d =)` (DECISION-026).
- [x] Marker-based selection for MAS / gene pyramiding, and a marker index for MARS:
  `marker_select()`; `additive_value()` is the MARS index (DECISION-029).
- [x] BLUP / EBV prediction verb: `predict_ebv()` (GBLUP / pedigree, known variances),
  `a_matrix()`, `prediction_accuracy()`, `selection_methods()` (DECISION-030).
- [x] Multi-trait BLUP: `predict_ebv()` with an individuals x traits `pheno` matrix and
  `var_a` / `var_e` covariance matrices (DECISION-032).
- [ ] Single-step (pedigree + genomic, `H`) BLUP — still deferred by maintainer
  decision D14 (`docs/SPEC-block3b.md`).
- [x] Progeny-mean scorer (progeny testing): `progeny_test()` (DECISION-027); families
  in a design via `mating_design()` / `mate()` + `families()`.
- [x] Multi-trait sequential rules: `select_ind(method = "culling")` and tandem
  selection (a `trait` vector on `pedigree()` / `recurrent_selection()`, DECISION-028).
- [x] Multi-population mating for crossbreeding: `crossbreed()` (two-way / backcross /
  three-way / terminal / rotational), `breed_composition()`, `heterosis()`
  (DECISION-031); `mate()` executes BD SPEC-0007 plans.

**Still open**
- [ ] Polyploid (tetrasomic) model — BD's `Wheat_div` is allotetraploid coded diploid
  per subgenome as an approximation (already `docs/ROADMAP.md` → "Polyploids").
  Maintainer decisions D22/D23: deferred to v3; the concrete autotetraploid driver is
  **potato**. (Disomic allotetraploids such as wheat are already modelled correctly
  by the diploid-per-subgenome coding.)
- [ ] Python package — BD's canvas already generates Python for the planned
  `simplephenotypes` API (already `docs/ROADMAP.md` §8b).
- [x] **`sample_parents()` stores the phenotype's trait, as `select_ind()` does** (BD request
  2026-11-24; BD `TODO.md`, "An OCS stage that is the first selection defines no trait").
  DECISION-048 stores the trait only in `select_ind()`. When OCS is the first selection on a
  phenotype (ph -> ocs -> DH -> ph2), `sample_parents()` returns parents without the trait,
  so the next phenotype stage re-fits the trait and its residual variance. Storing it makes
  BD need no change.
  *Done 2026-11-30: `optimum_contribution()` keeps the frozen trait on the `ocs` and `sample_parents()` stores it on the parents (test: ph → OCS → `sample_parents` → DH → ph2, no refit, no warning).*
- [x] **Vectorised founder-key hashing in `.founder_pedigree()`** (BD request 2026-11-24; BD
  `TODO.md`, same title). `as_population()` / `population_from_haplotypes()` key each
  individual with `paste(cis[, j], collapse = "")` + `paste(trans[, j], ...)` through
  `vapply`: 20 s of a 34 s alphasimr DH-stress cycle on a 10,000 x 14,000 population
  (BD `docs/validation/bancic-timing-2026-09-30-after-fix.md`). A column-wise hash in the
  Rust core (or over packed bit strings) would take milliseconds.
  *Done 2026-11-30: `founder_hash_core()` streams each integer column into the FNV-1a-128 hash; keys are byte-identical to the old ones (checked at 2,000 and 10,000 × 14,000). The R-side text assembly had already been vectorised since the BD measurement, so the starting point was 2.58 s, now 0.90 s at 10,000 × 14,000 (0.56 s → 0.18 s at 2,000); what remains is the serial FNV chain (~280 MB of text), not milliseconds.*
- [ ] **A `gxe()` layer in the `simulate_phenotype()` grammar** (BD request 2026-11-24; BD
  `TODO.md`, "A G×E trait (additive-by-environment)"). `gxe_value()` and
  `phenotype_value(gxe =, env =, var_env =)` exist (DECISION-049); BD needs the
  variance-partition layer so a G×E trait can be declared like the other layers (Bančič
  Program 4, BD SPEC-0005 §5C). Theory item: needs `docs/THEORY_REVIEW.md` sign-off.
- [ ] **Observed-scale (categorical) reference phenotypes for a threshold trait** (BD request
  2026-12-02; BD SPEC-0044 R6, BD `TODO.md` "Criteria on carried stages").
  - **Problem.** BD phenotypes a genomic-selection reference population with
    `phenotype_value(x, qtn, effect, d, var_e)` on the candidates' frozen effects. That returns a
    continuous value, the liability for a threshold trait. The candidates' records are categorical
    (`liability_threshold()`).
  - **BD today.** It refuses a `train` input on a stage whose trait 1 has a threshold.
  - **BD needs.** A way to score a new population on the observed scale with a stored trait's
    thresholds. For example, a `threshold =` argument on `phenotype_value()`, or applying the
    `threshold` that `population_trait()` reports. BD must not re-derive the cut-points itself
    (BD ADR-0004).
  - **Theory item.** The cut-points are defined on the base population's liability scale, so the
    reference population must be thresholded on the same scale. Needs `docs/THEORY_REVIEW.md`
    sign-off.

---

## Block 3C — Post-audit follow-ups (independent dual-model audit, 2026-09/10)

Status 2026-10-01 (round 9, branch `chore/followups-and-gaps`, uncommitted): the follow-ups and
gaps below marked [x] are implemented and documented in `NEWS.md` ("Follow-ups and gaps after the audit"),
DECISION-036/041 addenda and DECISION-042. Status before round 9: audit and review rounds 1-4 and the SPEC-0020 engine requests (items 1, 2,
3, 5, 6, 7, 8 above, the interference propagation and their review fixes; DECISION-033 to 041)
are all on `master` (PR #13 merged, CI green including vignettes and the installed-package
tests). Local suite: 63 files, 5761 expectations, 0 failures; local `R CMD check` 0 errors /
0 warnings.

**Housekeeping (do first)**
- [ ] Update the main checkout (maintainer: it holds uncommitted work, not touched by an agent).
  As of 2026-10-04 it is on `docs/todo-status-2026-10-02` with an uncommitted `TODO.md`, a mode change
  on `R/grammar_realize.R` and four deleted `man/` pages (`Base_line_*`, `Genotypes`, `Phenotypes`).
  Decide what to keep, then `git switch master && git pull`.
- [x] Unmerged work of another session: worktree `.claude/worktrees/dominance-argument-effect-44d5c8`
  (branch `mac/dominance-argument-effect-44d5c8`, based on the old master) has UNCOMMITTED edits to
  `NEWS.md`, `R/grammar_layers.R`, `R/qc_filter_geno.R`, `docs/SPEC.md`, `man/dominance.Rd`. It will
  conflict with the merged work (grammar and NEWS/SPEC changed): rebase on `master`, run the suite
  and the installed-package tests, then open its own PR.
  *Done: merged as PR #14; the worktree and branch are gone.*
- [x] Items **4** (G x E, done: DECISION-049) and **9** (coalescent founders: full MaCS-style
  coalescent chosen 2026-10-03, see `docs/SPEC-coalescent.md`) in the PRIORITY list are decided.
- [x] Evidence is gitignored and lives only in the audit worktree
  (`.claude/worktrees/kind-shamir-c7d1df/.tmp/`): copy `.tmp/audit-2026-09-29/` (reports,
  equation-to-code PDF) and `.tmp/codex-review*/` to a permanent folder before the worktree is
  deleted.
  *Done: copied to `.tmp/evidence-kind-shamir-c7d1df/` in the main checkout (still gitignored, so
  back it up outside the repository too).*
- [x] Delete merged branches and leftover worktrees: local `mac/project-audit-theory-mapping-c597aa`,
  `mac/ultrareview-mode-benefits-2da369`, `feat/spec0020-engine-requests` (also on `origin`), the
  agent worktree/branch `worktree-agent-abf14fefa4d4acf18` (its changes are already merged) and, after
  the evidence is copied, the worktree `kind-shamir-c7d1df`.
  *Done: none of them is left (checked 2026-10-04).*

**Reviews still owed (the other model must review genetics changes, AGENTS.md)**
- [x] Codex re-review of the round-4 changes (script to write, adapt
  `.tmp/codex-review-round3.sh`): R4-1 (`.tune_lambda()` purely relative above-optimum band,
  `R/select_ocs.R`) and R4-5 (`.tx_mimic_scale()` always rescales to the requested per-gene
  variance, counted warning when ill-conditioned, `R/transcriptome_simulate.R`).
- [x] Codex review of the last fixes of PR #13 (validation and wording only, 24 tests): the
  overwrite warning for default-named `as_numeric()` output files, `.check_counted()` rejecting
  matrices, the DECISION-038 index row.
- [x] Codex review of round-3 items never sent to Codex: 11-column HapMap guard (R3-6),
  integer genotype schema (R3-7), heterosis retention text (R3-12), `h2_*` documentation
  (R3-14), case-insensitive orientation labels (R3-5).
- [x] Interference rubric item M4 added to `docs/THEORY_REVIEW.md` (2026-10-03); McPeek & Speed (1995,
  Genetics 139:1031-1044) and Housworth & Stahl (2003, AJHG 73:188-197) verified on PubMed and cited in full
  in `?cross`.
- [x] Codex reviews owed for round 9 (genetics / contract changes; the implementer is not the
  reviewer): (a) the `simplePHENOTYPES.interference` option resolution in `.check_interference()`
  (`R/cross_mating.R`) and the `combining_ability(method = "expected")` interplay (DECISION-041
  addendum); (b) the V1 direct-LD retry rule and the dominance-walk repair (`qtn_linkage()`,
  `.ld_direct_violation()`, `.ld_attempt_seed()`, `.ld_run_attempt()`, `.v1_validate_seed_arith()`,
  DECISION-042), including whether rejection sampling over seeds is acceptable; (c) the
  `counted_column` override semantics (`as_population()` ignores the attribute when the column
  exists, even if they disagree; `.has_counted_col()` and the all-`NA`-logical-as-unknown rule;
  DECISION-036 addendum); (d) the vQTL equation `scale(base) + k * sigma_i * z`,
  `k = sqrt((1/h2 - 1) / median(sigma)^2)` against Murphy et al. (2022) (citation not re-verified;
  `test-adopt-v1-pleio.R` hard-codes it, so confirm it before the Python port uses it as an oracle);
  (e) `.stable_key()` byte-identity (not genetics).
  *Done 2026-10-04 (the four review items above): `.tmp/codex-review-owed.sh`, reports in
  `.tmp/codex-review-owed/`. PASS: R3-5/7/12/14, DECISION-038 row, `.check_counted()`, the overwrite
  warning, interference option resolution (a), LD retry determinism and v1 parity (b). Fixed after the
  review (NEWS "Fixes from the independent theory reviews"): HapMap character matrices; counted column vs
  attribute disagreement (DECISION-036 revised); OCS penalty search on extreme `G` scales; mimic rescale
  on extreme variances; direct-LD pairs sharing a position; `.stable_key()` locale dependence. vQTL `h2`
  (d) is a median-sigma calibration, not population heritability: kept for v1 parity and documented
  (changing it is a maintainer decision). Codex re-review of these fixes: see the next item.*
- [x] Pre-PR gate: CI found two failures the local suite could not (2026-10-01): the `v1-to-v2`
  vignette (a seed that picked homozygous loci) and 8 tests that assume a source checkout or
  undeclared packages. Before opening a PR run (a) a full `R CMD check` **with vignettes**
  (needs pandoc), and (b) the tests against an INSTALLED copy (tests must skip when `R/`,
  `docs/`, `benchmarks/` are absent: use `skip_if_no_source()`; declare or avoid optional
  packages); consider a test that evaluates every vignette's code.
  Round 9 added the tools (`tests/testthat/test-vignettes.R`, `dev/test-installed.sh`); the gate
  itself is still to run once the tree settles: the last full installed-mode run (66 files, 909
  tests, 0 errors, 18 skips by design) predates the final edits, so re-run
  `bash dev/test-installed.sh`, `devtools::test()` (edition 3, one serial pass) and a full
  `R CMD check` with vignettes.
  *Done 2026-10-04: installed-package run 88 files / 9674 expectations / 0 failures (57 skips by
  design); `devtools::test()` 0 failures; `R CMD check` with vignettes 0 errors / 0 warnings (the
  remaining NOTE is an OpenMP /tmp warning from the sandbox; the NEWS.md NOTE was fixed by removing
  version-like dates from subheadings). Final tree: `devtools::test()` 10172 passed / 0 failed;
  `R CMD check` 1 NOTE (the sandbox one).*

- [x] Codex re-review of the 2026-10-04 fixes (isolated worktree run; result to record here).
  *Done 2026-10-04, two rounds in a throwaway worktree (its reports were removed with it; the summary
  is here). Round 1 confirmed the HapMap-matrix, counted-merge and LD-position fixes and found: OCS overflow at
  a subnormal `G` scale, an "exact" variance claim with a 1e16 mean, `.stable_key()` still
  locale-dependent for non-UTF-8 bytes, the vQTL equality case, and assistant names added to tracked files.
  All fixed; round 2: THEORY PASS, two small items (an infinite reported `lambda` at equal extreme scales,
  one remaining "exactly" in SPEC-transcriptome) fixed afterwards with tests.*
  Lesson: run reviews in a separate worktree; the first run (in this worktree) deleted the regenerated
  equation map, taking it for a test artifact.
- [ ] Maintainer decision: keep the v1 vQTL equation (`k^2 = (1/h2 - 1)/median(sigma)^2`, documented
  as a median calibration) or switch to `mean(sigma^2)` so `h2` is the population ratio (breaks the
  hard-coded `test-adopt-v1-pleio.R` value and seeded v1 vQTL output).
- [ ] Codex re-review of the last three export fixes of PR #16 (owner-only 0700 stage directory,
  stage-directory name avoiding requested outputs, leaf-length check on the one-file call of
  `write_phenotypes()`): covered by tests, but they were merged after the last Codex round (12).
  Rounds 8-12 of the PR #16 review (`.tmp/evidence-kind-shamir-c7d1df/codex-review8..12`) ended with
  THEORY: PASS for both groups; the export implementation kept finding POSIX filesystem corner cases.
  Known limits, documented: hard links are not detected as the same file; the staged commit is
  best-effort POSIX and was not exercised on Windows.

**Open from PR #16 (passed QTNs, export)**
- [ ] `epistasis()` is still not available under `architecture = "ld"` (no linked-pair construction for
  sets, DECISION-023/043); decide whether a user-passed construction is wanted.
- [ ] V1 `create_phenotypes(QTN_list = )` is still rejected with `architecture = "LD"` (frozen legacy,
  DECISION-037 / D1); pick and pass work in pleiotropic and partially pleiotropic.
- [ ] Under `"ld"`, ownership of a causal locus holds across layers and within each replication, not
  across the replications of one `vary_qtn` layer (enforcing it would change the historical first-layer
  draws; DECISION-043). Revisit only if a use case needs it.
- [ ] Default pleiotropy draw (no `qtn`, no `effect`) is unchanged: effects come from the implicit
  `cor = 0` draw, and `pi < 1` still creates trait-specific loci; the maintainer said single-trait QTNs
  belong to `complex_phenotypes()`: decide whether to remove them from the default draw.
- [ ] `write_phenotypes()` returns a named vector of paths (not `file`) when companion files are written:
  confirm this is the wanted contract.

**Open follow-ups from the new features**
- [x] `.stable_key()` in `R/cross_pedigree.R` vectorised (identical keys, ~3x faster; 31% -> 13% of a
  `double_haploid(n = 100)` call at 14,000 markers).
- [x] `cross_usefulness()` `"dh"` / `"selfcross"`: interference dispersion tested
  (`test-gap-usefulness-interference.R`: index of dispersion ~0.93-0.97 default, ~0.56-0.59 at nu = 20).
- [x] Scheme-level interference default: option `simplePHENOTYPES.interference` (DECISION-041 addendum).
  Open: `NULL` cannot switch the option off for one call (an `interference = FALSE` spelling was not
  implemented); optional `@param interference` wording of `select_schemes.R` / `select_combining.R` /
  `select_progeny.R` / `select_usefulness.R` ("`NULL` uses the option, see `cross()`").
- [x] The default-name overwrite warning of `as_numeric()` now fires when the file is written, so a
  failed conversion no longer warns.
- [ ] `reps` with a derived transcriptome layer is conditional on a fixed transcriptome
  covariate (DECISION-038); revisit if a per-record transcriptome environment is wanted.

**Known gaps left open on purpose**
- [x] `counted_allele` persistence: opt-in `as_numeric(counted_column = TRUE)` writes/reads a
  `counted` column after `cm` (DECISION-036 addendum; default output byte-identical). Open:
  - [ ] the attribute is still not realigned by `[` on a data frame (same-length reorders stay
    silently stale; the column route is immune). Suggested: name the attribute by marker id and align
    by name in `as_population()` (three existing tests pin the current shape with `expect_identical`),
    or keep it documented only.
  - [ ] the frozen v1 readers (`genotypes()`, `create_phenotypes()`, `-(1:5)`) reject a table with the
    `counted` column ("numeric marker data must contain numbers only"); users pass `num[-6]`.
    Left as is (frozen legacy).
- [x] testthat edition 3 (`Config/testthat/edition: 3`; 9 failures fixed in 8 files, no expectation
  loosened). Open: one serial full-suite pass after the DESCRIPTION line (the per-file pass was
  clean).
- [x] V1 direct LD search: first attempt unchanged, then up to 50 retries (DECISION-042); the
  dominance models went from ~5% to essentially all seeds. Open:
  - [ ] indirect LD is not retried (about 30-45% of seeds stop with the LD-contract message;
    `V1C-F4` pins it).
  - [ ] `model = "D"` still stops for about 20% of seeds at the separate "All individuals are
    homozygote for the selected dominance QTNs" guard; extending the retry criterion to "at least one
    heterozygote per trait and replicate" changes which seeds are accepted, so it needs a decision.
  - [ ] the additive and dominance branches leak a GDS handle on every error exit (as before).
  - [ ] a doomed direct-LD search costs up to 50 attempts (~1.5 s each on the maize panel, ~45 s for
    a window that scans every marker).
- [x] The two fixed-table PLINK tests (`.plink_calc_lnlike`, `.plink_blocks_classify`) are written
  (`test-adopt-v2-io.R`, with `.plink_hap_rsq` hand tables and the kept/removed partition). Still not
  done: seeded random panels against a PLINK binary (needs the binary and new committed fixtures).
- [x] Adoption of the audit's proposed tests (`.tmp/audit-2026-09-29/reconciliation/*` section 6):
  141 new test blocks (about 1,700 expectations) for the v2 engine in 8 files
  (`test-adopt-v2-grammar|effects|selection|ocs|prediction|transcriptome|crossing|io.R`) and 51 blocks
  (about 770 expectations) for the frozen v1 engine and the build scripts in 3 files
  (`test-adopt-v1-core.R`, `test-adopt-v1-pleio.R`, `test-adopt-aux.R`). Proposals already covered by
  existing tests were listed, not duplicated. Remaining: tests that are `skip("known defect")` until
  their fix lands (EFFECTS-D1, IO-N1, SEL-C12, SEL-C6, OCS-ADOPT-1, V1-A1, AUX-N1, AUX-N2: remove the
  skip with the fix); proposals NOT adopted: new frozen RDS references (they would be blessed from the
  code under test), seeded PLINK panels (needs a PLINK binary), the PRED/USE citation-page items, the
  dev/setup.sh and shellcheck tests, `benchmarks/benchmark_as_numeric.R` end to end, weak blocks in other
  owners' older test files (`test-shim.R`, `test-crossbreed.R` top-level `set.seed`,
  `test-nonadditive-cor.R` seed-search skips).
- [x] Observations from the adoption work, not defects: `as_numeric(<character matrix without HapMap
  columns>, from = "hapmap")` fails with the base-R "subscript out of bounds" instead of a package
  diagnostic (LOW); `CITATION.cff` version (2.0.0.9001) trails DESCRIPTION (2.0.0.9002); a stray
  untracked `tests/testthat/Rplots.pdf` appeared during the round from a test that plots without
  `pdf(NULL)` (delete it; find the test).
  *Done 2026-10-04: the 11-column guard in `handle_hapmap()` now also covers matrices (test in
  `test-fix3-iocross.R`); `CITATION.cff` already matched DESCRIPTION and every plotting test already
  opens a null device, so `Rplots.pdf` no longer appears.*
- [x] Unverifiable citation pages (e.g. PRED-F3 Ceron-Rojas, AUX-F20 CRAN baseline version,
  Meuwissen 1997 / Baik et al. 2005 equation pages): confirm against the sources before the
  Python port quotes them.
  *Done 2026-10-04 as far as the sources are reachable: Crossref confirms the metadata of
  Ceron-Rojas et al. 2026 (Nat Commun 17:1991), Meuwissen 1997 (J Anim Sci 75(4):934) and Baik,
  Ben Arous & Peche 2005 (Ann Probab 33(5)); the Ceron-Rojas article describes the QGSI as additive,
  squared and cross-product GEBV terms, which matches `.quadratic_index_score()`; CRAN still serves
  1.3.0 (published 2021-01-20), so `cran-comments.md` is right (AUX-F20). Equation and page numbers
  inside Meuwissen 1997 and BBP 2005 (paywalled) remain unverified: the Python port should cite the
  DOI only, not an equation number.*

**Before the Python re-creation**
- [x] Use `.tmp/audit-2026-09-29/simplePHENOTYPES_equation_code_map.pdf` (equation to code map)
  and `V1_AUDIT_REPORT.md` / `V2_AUDIT_REPORT.md` as the porting checklist; regenerate the PDF
  line numbers after the fixes (they refer to the pre-fix tree).
  *Done 2026-10-04: `docs/simplePHENOTYPES_equation_code_map.md` (+ PDF) has every reference
  moved from `c511c6f` to `e666a2c` by git line mapping; Appendix C lists the 51 references whose
  lines were edited since the audit (re-check those equations before porting them).*

---

## Block 4 — CRAN submission

- [x] All parity tests passing (no `skip()`s remaining in `test-v130-parity.R`).
- [ ] `devtools::check_win_devel()` passes.
- [x] `rextendr::vendor_pkgs()` run; bundle < 5MB *(`src/rust/vendor.tar.xz` 532 KB;
  package tarball 2.8 MB, 2026-09-29)*.
- [x] `cran-comments.md` written explaining v2 changes.
- [ ] `devtools::release()`.

---

## Quick Reference — starting a Claude Code session

```
@CLAUDE.md @docs/ARCHITECTURE.md @docs/DECISIONS.md @docs/SPEC.md @docs/NEXT_STEPS.md
```
One conversation per feature. Plan mode for all new work.

---

## Appendix — legacy backlog (formerly `TODO_newfeatures.md`, June 2026)

> Merged here on 2026-10-02 so there is a single TODO file. Item numbers (7, 8) are kept
> because DECISION-011 and `docs/ARCHITECTURE.md` cite "item 7". Open items are candidates
> for `docs/ROADMAP.md`, which is the triaged wish-list; this appendix is history.

### 7 · Phase 0 workspace bootstrap

> **DROPPED (DECISION-011).** The Cargo-workspace layout below conflicts with the
> single-rextendr-package decision required for CRAN. Kept here struck-through for history.
> Python/Shiny sharing is revisited later without a multi-crate split.

- `[x]` Update `.gitignore` (add Rust entries)
- `[-]` ~~Create `.claudeignore`~~
- `[-]` ~~Create root `Cargo.toml` (workspace members: `core`, `py-pkg`)~~ — single package
- `[-]` ~~Create `core/` Rust library scaffold~~ — use `src/rust/` via rextendr instead
- `[-]` ~~`git mv` R package files into `r-pkg/`~~ — package stays at repo root; run
  `rextendr::use_extendr()` in place
- `[-]` ~~Create `py-pkg/` via `maturin new --bindings pyo3 py-pkg`~~ — `python/` subdir later
- `[x]` Create `docs/SPEC.md`, `docs/DECISIONS.md`, `docs/BUGS.md`, `docs/NEXT_STEPS.md`
- `[ ]` Add PostToolUse hooks to `~/.claude/settings.json`

---

### 8 · New features (Phase 4 — implement in Rust after port)

These are queued for after the R → Rust port is complete. Do not implement in R.

#### Core simulation

- `[x]` Simulate null trait directly (no QTN effect) — `simulate_phenotype(geno)` with no layers (2026-10-03)
- `[x]` Provide QTN list for only one effect type (add/dom/epi/var) and randomize the other — `qtn =` on each layer (2026-10-03)
- `[x]` Proportion of variance explained by a subset of QTNs — stacked layers, see `?additive` example (2026-10-03)
- `[x]` Simulate alleles in repulsion (repulsion phase LD) — `simulate_phenotype(architecture = "ld", ld_phase = "repulsion")` (2026-10-02)
- `[ ]` Different means per sub-population (PCA-based)
- `[x]` Simulate independent traits with QTNs from different chromosomes — `distinct_chr = TRUE` (2026-10-03)
- `[x]` Fix h2 and vary number of QTNs (discuss with Kaio) — `h2` + `n_qtn` / `vary_qtn` (2026-10-03)
- `[ ]` Implement GxE via envirotyping
- `[ ]` Implement GxB — add extra random variable to total genetic value (without changing `pheno()`)
- `[x]` Simulate HTP: allelic effects must be correlated across environments — `cor_ar1()` for `cor` / `resid_cor` (2026-10-03)
- `[x]` Categorical phenotypes via threshold model: y=1 if l<γ1, y=2 if γ1<l<γ2, …, y=C if l>γ(C-1) — `liability_threshold()` (2026-10-03)
- `[x]` Create `create_complex_phenotype()` — combine multiple architecture types — `complex_phenotypes()`
- `[x]` Co-heritability in the package (rGh1h2) — `coheritability()` (2026-10-03)
- `[x]` Simulate eQTL — `simulate_transcriptome()` / `transcriptome()` (DECISION-022)
- `[ ]` Haplotype-based simulation
- `[x]` Genetic map integration (Kaio) — `synthetic_map()`, map-aware `Population`; vignette `genetic-maps`
- `[ ]` Polyploid support — encode each homologous chromosome separately (0/1 per chromosome)

#### Input / output

- `[x]` Read `.gz` compressed genotype files — `as_numeric()` reads `.gz`/`.bz2` (2026-10-03)
- `[-]` GDS to VCF conversion (package `SeqArray`) — rejected for this package (ROADMAP §5; use SeqArray)
- `[x]` Filter non-polymorphic SNPs — `filter_geno(remove_monomorphic = TRUE)` (2026-10-03)
- `[x]` Subset individuals — `simulate_phenotype(individuals =)` (2026-10-03)
- `[x]` Relative path support for `home_dir` — legacy `create_phenotypes(home_dir =)` (2026-10-03)

#### Diagnostics & tooling

- `[ ]` Diagnostic plots (QQ, Manhattan, trait distributions)
- `[x]` Unit tests (testthat)
- `[-]` Power calculation — vignette only, not a function (ROADMAP §4/§5)
- `[-]` Wrapper for GWAS tools: GAPIT, GEMMA — companion package recommended (ROADMAP §5)

#### Interfaces

- `[-]` Shiny app — outside the CRAN tarball; reframed as the breedingDesigner canvas (ROADMAP §5, §8a)
