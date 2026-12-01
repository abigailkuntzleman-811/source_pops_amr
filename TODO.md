# TODO


Grouped by kind of work. Figures come first because the text depends on them.
Figure numbers follow the current manuscript: S1 demographic models, S2 UpSet,
S3 HMMix recovered, S4 simulated recovered, S5 IBD segment lengths, S6 real IBD
boxplots, S7 simulated IBD boxplots, S8 Indigenous ancestry vs IBD, S9 African
ancestry vs IBD, S10 ancestry-aware IBD ratios, S11 simulated donor vs standard slopes.
Tables: S1 shared vs unique by background, S2 masked regions, S3 unrelated individuals.

## 1. Regenerate figures

- [x] Fig 2: recovered archaic ancestry from EUR/AMR tracts with the new joint-caller LAI calls (already in Overleaf)
- [x] Mask IBD pileups in the hap-ibd output (`hapIBD_calls/03_mask_pileups.py`; 12 regions, 30.8 Mb)
- [x] Fig 4, S8, S9: rerun with masked IBD, KING unrelated set and new LAI calls, and upload to Overleaf
- [x] S7: simulated IBD per pair with the corrected (joined) IBD (`figure_code/fig6/03_plot_sim_ibd_per_pair.py`), and upload to Overleaf
- [x] Fig 3: rerun with masked IBD and KING unrelated set, and upload to Overleaf
- [x] S10: run `figure_code/figS7_ancestry_aware_ibd/01_ancestry_aware_ibd.py` (masked IBD, new LAI, KING set), new table, and upload to Overleaf
- [x] S6: masked IBD and KING unrelated set (`figure_code/figS4_ibd_boxplots/01_plot_real_ibd_per_pair.py`), new table, and upload to Overleaf
- [x] Fig 6 and S11: rerun with the repo scripts (IBD fix, tract-overlap fix, 1000 replicates) and upload to Overleaf
- [x] Upload the remaining regenerated figures to Overleaf (Fig 6, S11)
- [x] Fig 6: bigger, legend inside upper left, y axis from 1, new y label; uploaded
- [x] S4: recomputed over 1000 replicates; uploaded
- [x] Fig 1 drawn from code as published (A Neanderthal, B Denisovan; numbers identical to the notebook)
- [x] Style pass: larger axis labels and text on Fig 1, 2, 3, 6, S4, S6, S7, S10, S11; "per pair" lower case; scientific-notation axes on Fig 1, 3, S4

## 2. Statistics

- [x] S6 and S7 statistics redone and in the captions (S6: bootstrap over individuals; S7: one value per replicate, Wilcoxon signed-rank vs IBS from the same replicate; both Holm-corrected; `figS4_ibd_boxplots/02_stats.py`, `fig6/04_sim_ibd_stats.py`)
- [x] S11: rerun with the new band (mean of the 1,000 per-replicate lines +- 95% CI across replicates; previously the CI of one regression on all samples pooled) and re-upload to Overleaf; caption: band = 95% CI across 1,000 replicates; test compares per-replicate slopes (Welch); call the differences differences in slope (cM per 50 Mb per unit EUR proportion), not "inflation of IBD"; PEL donor slope is flat (0.09)
- [x] S11 caption/Results: report the replicate-paired p for the slope difference (not the pooled interaction p), and the slopes themselves (e.g. PUR donor 7.93 vs standard 2.99 cM; with 1000 replicates any real difference gives a tiny p)

## 3. New analyses and additions

- [x] Reviewer request: shared vs unique archaic ancestry on European vs Indigenous tracts: supplementary Table S1 added with caption (archaic Mb now from the same 100 draws as the percentages; percentages unchanged). All archaic only (joint-caller calls have no Neanderthal/Denisovan label)
- [x] Discuss Table S1 in the Results text (done). Still to do: write the response to the reviewer (Methods done) (shared ~18-21% vs ~49-53% expected under the shuffled null, all p < 0.001; European-only largest in every population; noisy local ancestry pushes toward the null)
- [x] Add the UpSet plot to the paper (combined A Neanderthal, B Denisovan, C all; `upset_combined.png`)
- [x] Discuss the UpSet figure (S2) in the Results text (Methods done)
- [x] Supplementary table of masked pileup regions (12 regions, 30.8 Mb; `hapIBD_calls/04_masked_regions_table.py` writes CSV and LaTeX)

## 4. Results and interpretation (after figures are final)

- [x] Fig 2: interpretation; in the new figure PEL's EUR and AMR curves end nearly equal and PEL's AMR curve is above its EUR curve for most of the range
- [x] Fig 4 and abstract: after masking, MXL is weakly positive (rho 0.26) and PEL shows no relationship (rho -0.07); the abstract and Results (caption done) say no correlation for MXL and a weak negative trend for PEL
- [x] (Results done Nov 30; Discussion + abstract still) Fig 4 storyline: PUR and MXL now have the same rho (0.26, p = 0.007 and 0.038); only CLM is strongly positive (0.77). The "CLM and PUR positive vs MXL and PEL not" contrast (abstract, Results, Discussion) needs rethinking: the split is now CLM vs the rest
- [x] (Results done Nov 30: multiple donors now framed as explaining MXL's weaker correlation vs CLM, with PCA; Discussion still) Fig 6 / S11 framing: the multiple-donor simulations are framed as explaining MXL's lack of a positive correlation; revisit now that MXL is weakly positive. New Fig 6 mean slopes over 1000 replicates (+- SE): standard 0.35 +- 0.07, one donor 5.73 +- 0.09, two donors 2.67 +- 0.08, six donors 0.71 +- 0.07. Note: simulated IBD is a total over the 99 other haploid samples, not IBD_bar_i, so these slopes are not on the same scale as the real-data slopes in Fig 4 (do not compare them directly). Single replicates are noisy (slope SD 2.1-2.8, pooled R2 < 0.08), worth a clause in the caption
- [x] S8 caption: MXL no longer positive (rho -0.23, n.s.)
- [x] (Results done; Discussion line still says African unrelated, see reviewer item) S9 Results/Discussion (caption done): "negatively correlated in all populations" no longer holds for MXL (rho 0.11, n.s.)
- [x] Fig 3 Results: "MXL has the least amount of IBD sharing of all four admixed groups" no longer holds; PEL is lowest (mean cM per haplotype pair: PEL 0.28, MXL 0.33, CLM 3.67, PUR 5.14)
- [x] (old Discussion text deleted) Fig 3 Discussion: "PEL shows levels most similar to those observed in East Asian populations" doesn't really hold; PEL (0.28) is as close to European (GBR 0.29, CEU 0.24) as to East Asian populations (CDX 0.35, CHS 0.22)
- [x] Fig 3 Results/Discussion: PUR and CLM are now above FIN (2.80), not "comparable"/"more similar" to it
- [x] Fig 3: "not correlated" claim dropped; reframed as a check that archaic sharing is not driven by recent relatedness (no test)
- [x] S10 figure: re-upload (now drawn with the notebook's seaborn code: density per log10 unit, unfilled; the old version used density per linear unit, which pushed the peaks one to two decades left). Caption: histograms show only pairs with non-zero ratios; y axis is density per log10 unit, each ancestry normalized separately
- [x] Re-upload Fig 4, S8 and S9 (confidence band restored to the notebook formula, t x residual SD; no star in titles)
- [x] S10 caption: nearly done (example now 53.4%, letters dropped, non-zero pairs, axes). Left: decide whether to switch the y axis to proportion of pairs per bin (`stat="probability"`, same shapes, easier caption) or keep density per log10 unit; fix `log$_10$` -> `log$_{10}$`; move the no-IBD-anywhere sentence next to the table sentence
- [x] S10 Results: the EUR < AMR < AFR gradient in pairs with no IBD is gone (now within 1-3 points in every population); "shared African ancestry contains fewer IBD segments more often" still holds but only slightly. Higher EUR ratio in CLM/PUR than MXL/PEL still holds (mean 0.0017-0.0021 vs 0.00016-0.00017)
- [x] S10: pairs with zero IBD on shared ancestry are almost all pairs with no IBD anywhere (no IBD anywhere / EUR / AMR / AFR: CLM 53.2 / 53.4 / 53.4 / 55.4%, MXL 92.1 / 92.6 / 92.2 / 93.5%, PEL 92.1 / 93.5 / 92.1 / 95.1%, PUR 32.8 / 33.2 / 33.2 / 35.0%), so the zero fractions reflect overall IBD sharing, not ancestry; the non-zero ratio histogram is the ancestry comparison. (S10 checked: 30 pairs each in CLM/MXL/PEL recomputed by hand match exactly; same pairs as Fig 3.)
- [x] (Results reframed Nov 30: excess IBD on all ancestries in CLM/PUR -> bottleneck during/after admixture; Fig 4 CLM correlation -> additional European-linked effect, e.g. donor bottleneck or assortative mating. Discussion + response still to do) S10 key result (numbers from Nov 30): CLM and PUR have more IBD than MXL and PEL on every ancestry, not specifically European. Pairs with any IBD: CLM 45-47%, PUR 65-67%, MXL 7-8%, PEL 5-8% (same across ancestries). Median non-zero ratio, EUR / AMR / AFR (x10^-3): CLM 2.6 / 2.7 / 4.7, PUR 2.3 / 4.5 / 3.0, MXL 1.0 / 1.1 / 2.3, PEL 0.8 / 0.8 / 2.6. So S10 does not support a European-specific excess; consistent with a population-wide (post-admixture) effect in CLM/PUR, which bears on Referee 2's 'bottlenecks in the Americas' point. Reframe S10 Results and Discussion; note LAI noise biases toward no ancestry difference
- [x] DECIDED Dec 1: KEEP the old S10 density figure + table (the zero-IBD fractions support the Results claim, and the old Methods formula already matches, so no Methods change). Superseded: S10 replaced by the pooled single-panel figure (`03_pooled_ratio.py`, `ancestry_aware_ibd_pooled.png`): compare populations only. The ratio is inflated ~1/p for an ancestry rare in the population (IBD lands on matching ancestry ~p, shared ancestry ~p^2), so no within-population ancestry comparisons (drop the zero-fraction table, the EUR vs AFR vs AMR claims, and 'no excess on European'). Claim: CLM and PUR have ~10x the IBD of MXL and PEL on every ancestry -> excess not confined to European ancestry, consistent with a post-admixture bottleneck. Update Methods formula (sums over pairs, bootstrap over individuals), caption, Results
- [x] (old Discussion text deleted) S10 Discussion: "CLM and PUR distribution is bimodal ... wider distribution for MXL" is not visible in the new figure
- [x] (not needed: within-population ancestry comparisons dropped) S10 / limitations: the joint-caller local ancestry switches every few 300-SNP windows (~1,350 switches per haplotype on chr10 vs ~10-30 expected), so ancestry at a given position on a given haplotype is noisy; affects S10 most (and Fig 2 / reviewer analysis), not ancestry proportions
- [x] S6 Results: text says only "CLM and PUR have slightly more elevated levels of IBD than MXL and PEL"; add the test result (all four admixed populations > IBS: CLM, PUR p < 0.001; MXL p = 0.004; PEL p = 0.006, Holm)
- [ ] Results on S7 (standard model does not reproduce real IBD differences) and on simulated PEL in S11, once reruns are in

## 5. Methods and captions

- [x] IBD methods: describe pileup masking (100 kb bins above 3x median coverage; segment removal and trimming as in Guo et al. 2024) and report the hap-ibd version: 1.0 (15Jun23.92f), default parameters (min-seed 2.0, min-extend 1.0, min-output 2.0 cM, max-gap 1000 bp, min-markers 100, min-mac 2), HapMap GRCh38 PLINK maps linked from the hap-ibd README; results stable from 3x to 30x masking thresholds, and the chr10 pileup appears in all 26 populations
- [x] Methods: KING was run with `--unrelated --degree 3` (KING 2.3.2, LD-pruned SNPs from the hap-ibd input), so the unrelated set has no relatives up to **third** degree; the text says "no first or second degree relatives"
- [x] Simulation methods: say Fig 6 / S11 use total IBD each haploid sample shares with the other 99 over 50 Mb (not averaged); real-data IBD_bar_i is now defined per individual in the IBD Methods
- [x] Simulation methods: IBD from tskit with touching pieces joined into tracts of at least 2 cM, shared ancestors within 500 generations; admixture proportions from merged (non-overlapping) tracts
- [x] Clarify where the whole set vs the KING unrelated set is used, with sample sizes: Fig 2 and Table 1 use everyone with LAI calls (CLM 132, MXL 97, PEL 89, PUR 139); IBD analyses use KING unrelated individuals (Fig 4/S8/S9, with LAI: CLM 94, MXL 62, PEL 52, PUR 104)
- [x] Table 1: European admixture comes from the joint-caller LAI calls while shared Neanderthal ancestry comes from hmmix; resolve or state clearly
- [x] Methods: resolve the note to Jazeps on PEL counts (89 admixed PEL = 122 total - 33 used as the Indigenous American reference panel)
- [x] Replicate counts in captions: S11 done; S4 says 100 (now 1000); check Fig 6; S7 says 1000 (correct)
- [x] S6 and S7 captions: boxes, whiskers, haplotype pairs, zero pairs, tables
- [x] S11 caption: add that the y axis is each haploid genome's total IBD with the other 99, over a 50 Mb region (label now just cM); Fig 6 caption done. Re-upload Fig 6 (new across-replicate band, job running) and S11 after --replot for the new label
- [x] Fix cross-references: `Figure 3\ref{archaic_share_ibd}` prints "Figure 3 3" (Methods and Results); Discussion `Figure 3\label{archaic_share_ibd}` (\label should be \ref); Discussion sentence on EUR admixture vs IBD cites `\ref{eur_amr_recovered}` (Fig 2) instead of Fig 4

## 6. Checks

- [x] Table 1: new African proportions (CLM 0.15, PUR 0.20): checked; reference panels are all IBS and all YRI, values accepted
- [x] Masking used the maps in `data/raw/genetic_maps`: checked, same as hap-ibd's maps (chr1/chr10 median difference < 0.001 cM); regions before a map's first position (chr14, 15, 22) are extrapolated by hap-ibd

## 7. Housekeeping

- [ ] Delete the nine branches already merged into main (could not be done from Claude's session):
      `git push origin --delete explicit-exclusions fig2-pipeline fig4 fig4-pipeline figures-folder ibd-pipeline local-config reorganize-for-publication table1-pipeline`
- [ ] Decide on the `fig6` branch (its tract-overlap fix is now in main; its IBD code uses the old method)
- [ ] Remove the stray folder named `$HOME` in the repo on Oscar: `rm -r '$HOME'` (single quotes)
- [ ] Move the April lowercase `*_only_eur_/amr_archaic_recovered.txt` files out of `recovered_archaic_by_admix_prop`

## 8. Reviewer comments still open (response letter + text)

Referee 1
- [ ] IBD segment-length distribution (Referee 1): figure and caption done (S5). Still to do: cite it in the Results or Discussion with the median/90th-percentile lengths from `ibd_segment_lengths_summary.csv` to frame the timescale of the IBD (long segments = recent common ancestors, possibly after admixture); write the response
- [x] PEL is both an analysed population and the Indigenous reference (33 reference / 89 targets), and IBS is the European reference and the proxy source: add a couple of lines in Methods/Discussion; response still says "Need to ask Jazeps"
- [ ] European-only PCA limits (chromosome 1 only, masking affects dispersion, projection): soften the Results/Discussion claim that PCA shows MXL/PEL have more diverse European sources; write response
- [x] "European populations carry a more diverse set of archaic segments than Indigenous populations" is still in the Discussion; soften as promised in the response
- [x] African "largely unrelated or separated from relatives": check the Discussion wording is softened to match the response
- [x] Correlation as evidence of source relatedness: alternatives (recent structure, assortative mating, admixture timing, continued gene flow) in the Discussion; check it is done (response says "expand on the conclusion")
- [ ] Minor: ONE REMAINING -> Methods says "reference panel for Native American ancestry", should be Indigenous. (rest done) one label for Indigenous American ancestry everywhere (figures done: Fig 2, S4 and S10 legends now say Indigenous; still check text and captions); affiliation numbers (three are numbered 2 in main.tex) and countries; "Colombians from Medellin, Colombia" spelling; "analyses.."; reference 31 "Identity-by-Descent"; "individuals(Figure S8)" spacing; "within-popuation" (gone from the new Fig 3)
- [ ] Fig 5 font size (Jazeps; or say in the response that it was left as is)

Referee 2
- [ ] Discussion: Ongaro et al. 2019 (`european_genomic_impact`) PUR European ancestry mainly Iberian, alongside the PCA (all four cluster with IBS). Also note PUR has the tightest European cluster but only weak rho (0.26): a uniform source need not be a related one, and PUR's population-wide bottleneck (S10) adds IBD unrelated to European ancestry
- [x] Discussion (reviewer): the source-population argument focuses on the European source; say what is expected for the African and Indigenous sources (e.g. bottlenecked Indigenous founders would also inflate IBD, consistent with the S10 excess on all ancestries)
- [ ] Single-donor IBD boxplots (`figure_code/fig6/05_sim_ibd_per_pair_donor.py`, S7 redrawn with the S11 donor simulations): run, then decide whether to include. Expectation is only that donor-model admixed populations rise above IBS (10% donor size is arbitrary)
- [ ] Sex-biased admixture not modelled: response undecided; at minimum say it is outside scope and why
- [ ] Bottlenecks in the Americas not evaluated: response undecided. S10 result (excess IBD on all ancestries in CLM/PUR) is relevant evidence; use it in the response and Discussion
- [ ] Simulated IBD boxplots (now S7) questions: similarity across populations expected?, within-population variance, significance (done: Wilcoxon + Holm in caption), what each point is (done in caption). Still need the explanation of similarity and variance, and the response (currently ***TODO***)
- [ ] Shared/unique across populations (UpSet, S2) and across ancestry backgrounds (Table S1): done; write the responses (currently notes)
- [ ] Code availability: add a data/code availability statement with the GitHub link; response currently "working on this"
- [ ] Genome build, masks, maps (LD-based), post hoc filtering: done in Methods; write the response
- [ ] Unadmixed PEL selection: done (citation from Jazeps); write the response
- [ ] One abbreviation for the 1000 Genomes Project throughout; define all abbreviations at first use
- [ ] Population descriptors per the Coriell guidance (e.g. MXL "Mexican Ancestry in Los Angeles", not "Mexicans"); affects Table 1, Table S1, Results text
- [x] Full population descriptors in figure captions: defined in Methods (Data); Figs 2 and 3 spell them out; other captions point to Methods
- [x] Response letter: replace all *** placeholders; the "Notes to the reviewers about updated plots" should also mention masking, the KING set and the reruns

## 9. Consistency fixes in main.tex (found Nov 30, outside the Discussion)

- [x] Delete the duplicated old S10 paragraph (line ~201, ends "consistent with a bottleneck post-admixture"); keep the newer one (~203)
- [x] Abstract: correlations now strong CLM, weak MXL and PUR, none PEL; add the bottleneck around/after admixture finding; use 1000 Genomes descriptors instead of "Mexicans", "Peruvians"
- [x] (not needed, keeping old S10) S10 Methods formula: replace the per-pair ratio with the pooled sum over pairs (zero-IBD pairs included, 1,000 bootstrap resamples of individuals); delete "Pairs with no shared continental ancestry were removed" and "exclude pairs with 0 IBD"
- [x] Fig 2 caption says European > Indigenous "for all populations" at the highest sample size; Results says PEL approximately equal. Make the caption match the text
- [x] Heading "Identity-by-descent varies in admixed American populations and across continental segments": drop "and across continental segments" (S10 moved to the next section)
- [x] IBD defined three times with two spellings ("identical-by-descent" in Intro twice, "identity-by-descent" in Results); define once in the Intro as identity-by-descent
- [ ] Same wording for the bottleneck around admixture: line ~174 "bottleneck in the admixed American populations post-admixture" vs line ~203 "small founding population around or after the time of admixture"
- [x] Intro: stray period before citation "archaic ancestry. \cite{impact_admix_kelsey, JANnet}"
- [x] Author block: stray } after Ramachandran (before Huerta-Sanchez)
- [x] Intro last paragraph: "bottlenecks ... influences" -> influence; "ancestry-specific IBD sharing" -> the correlation between European ancestry and IBD
- [ ] SmartPCA Methods: PEL = 160 haplotypes, but 89 targets x 2 - 17 = 161 (every other population is exactly 2 x individuals); check with Jazeps or the PCA input
- [ ] Data section: "Southern Han Chinese (CHS)" missing ", China"

## 11. DEFERRED (Dec 1, for time): simulated mean IBD, standard vs single donor

Figure made (`06_plot_standard_vs_donor_boxplots.py`, `IBD_simmed_mean_standard_vs_donor.png`) but not in this submission; keep for a reviewer request. Items below only if it is added back.


- [ ] (DEFERRED) Run `python figure_code/fig6/06_plot_standard_vs_donor_boxplots.py` (replot only, seconds), copy `IBD_simmed_mean_standard_vs_donor.png` to the figures folder, add to the supplement before the slope figure (old S11 becomes S12)
- [ ] Caption: mean IBD per pair across all pairs (zeros included), one value per replicate; dashed line simulated IBS (reused from the standard runs, so Mann-Whitney against IBS); 1,000 replicates, 50 Mb haploid genomes
- [ ] Results (simulation section): mean all-pairs IBD relative to IBS, standard -> donor: CLM 0.61x -> 1.57x, PUR 0.74x -> 1.50x, MXL 0.47x -> 0.94x, PEL 0.55x -> 0.61x (all donor vs standard p < 0.001). A European donor bottleneck moves IBD in the direction of the real data, in proportion to European ancestry (real: CLM 21.5x, PUR 30.1x, MXL 2.0x, PEL 1.7x IBS). Do NOT claim the donor is insufficient for the magnitude: the 10% donor size is arbitrary, so magnitude is not a fair test. The argument that more than the donor is involved comes from S10 (excess on all ancestries), not from this figure. Among pairs with IBD the models barely differ (CLM, MXL +0.2 cM, p < 0.001; PEL, PUR n.s.), so the donor acts mainly through more pairs sharing IBD
- [ ] Methods: one sentence (IBD per pair from the existing single-donor tree sequences, as for S7; IBS from the standard runs)

## 10. Discussion (in progress, Nov 30)

- [x] Archaic arc rewritten (results, interpretation, Witt 2022 comparison, Denisovan, African-admixture caveat). Delete the old "To determine more specifically whether European segments..." paragraph, then tick the reviewer item on softening "European populations carry a more diverse set"
- [ ] Archaic arc, optional: Witt 2023 contrast (amount vs diversity); implications sentence (archaic variant frequencies in admixed samples depend on local ancestry; Witt 2023's PBS scan used whole-population frequencies; Mendoza-Revilla 2022 would need adding to the bib); local-ancestry errors make Table S1 conservative
- [x] Relatedness arc: rewrite to mirror the archaic arc. Outdated now: PUR/CLM "comparable to FIN" (above it), MXL/PEL superpopulation comparisons (drop), "positive in CLM and PUR but not MXL and PEL", African "across all" + "largely unrelated", "donor bottlenecks we do not model" (we do model one; not its strength or a post-admixture bottleneck). Missing: S10 and the two non-exclusive explanations
- [x] Relatedness arc answer to the Intro question: relatedness reflects both the admixed populations' own founding history (excess on all ancestries, S10; Browning, Mooney) and relatedness of the European donor (Fig 4 correlation, strongest in CLM; donor sims sufficient; multiple donors weaken, MXL). Keep balanced, don't make the bottleneck sound minor
- [x] Relatedness caveats: ancestry proportions sum to one (S8/S9 not separable); PCA dispersion tracks European proportion; PUR tight cluster but weak rho; donor size arbitrary; no post-admixture bottleneck simulated (offer as future work / if a reviewer asks); timing differences (Medina-Muñoz); S10 alternatives: all sources small at founding (indistinguishable from after admixture), and sampling of distant cousins beyond KING degree 3
- [x] Closing: reference panel proxies (IBS European reference and proxy source; PEL Indigenous reference and analysed population), four populations only, non-European sources (reviewer), sex bias

## 12. Cross-check of manuscript vs response letter (Dec 1)

### 12a. Response letter quotes text that is no longer in the paper
- [x] R2 Figure 2 response quotes "...yet ultimately recovers more archaic ancestry from the European segments across the entire population". Paper now says PEL "recovers approximately the same amount of archaic ancestry from European and Indigenous ancestry segments". Update the response quote and the claim
- [x] R2 readability response quotes "In addition to influencing archaic diversity, we aim to determine how donor population relatedness influences admixed relatedness" and names a section "Donor population relatedness..." -- both gone (section is now "Relatedness in admixed populations varies with continental ancestry proportions")
- [x] R2 readability response quotes "The absence of this relationship in MXL and PEL may be due to lower levels of relatedness in the source donor European populations..." -- gone, and MXL is now significantly positive. Section is now "MXL and PEL may derive European ancestry from more varied sources"
- [x] R1 alternative-explanations response quotes a sentence ending "...or varying strengths of bottlenecks in European donors may influence the diversity of European ancestry in the admixed populations". Paper ends "...may influence how IBD is correlated with European admixture proportions in admixed populations" and drops the bottleneck-strength clause
- [x] R1 selection response quotes "the patterns that"; paper says "the pattern that" (verbatim quote, trivial but fix)
- [x] R1 archaic-diversity response cites "Figure S3" for simulated ground-truth recovered archaic ancestry; it is now S4 (S3 is HMMix recovered)

### 12b. Unsupported or contradictory claims in the paper
- [x] ABSTRACT (highest priority): still says "no significant correlation in Mexicans and a weak negative trend in Peruvians" (now MXL rho 0.26 p=0.038 significant; PEL rho -0.07 n.s.) and "positive correlation ... in Puerto Rican and Colombian groups" (now CLM strong, MXL and PUR weak). Also uses "Mexicans"/"Peruvians" -- the one place R2's descriptor request is unfixed, though response 123 claims it is fixed. Add the bottleneck-around-admixture finding
- [x] Figure 2 caption says "For all populations, more archaic ancestry can be recovered from the European segments ... at the highest sample size"; Results says PEL approximately equal. Caption must match the text (this is the figure R2 asked about)
- [x] Intro last paragraph still contains, verbatim, the sentence R1 quoted against the paper: "Finally, we use simulations to understand how bottlenecks in the European source population influences ancestry-specific IBD sharing" (also "influences" -> influence; "ancestry-specific IBD sharing" is not what the simulations measure)
- [x] S10 Methods still the old per-pair ratio excluding 0-IBD pairs; Results now describes the pooled version (see section 9)
- [x] Heading "Identity-by-descent varies in admixed American populations and across continental segments": drop "and across continental segments" (see section 9)

### 12c. Reviewer points not fully closed
- [x] R1 PEL/IBS dual role: Methods state the proxies but nothing reconciles the dual role in the Discussion (PEL is both Indigenous reference and analysed population; IBS is both European reference panel and proxy source). This is the reference-panel caveat for the Discussion close
- [ ] R1 PCA: Results caveat is in, but R1 also asked to frame it as descriptive and note the reference panel cannot represent historical European sources ("consistent with greater dispersion relative to the available 1000 Genomes European reference panel")
- [x] R2 limitations: response promises an expanded section distinguishing tested vs untested processes; the current closing paragraph is three sentences. Add "we did not model a post-admixture bottleneck in our simulations" here or at the end of the preceding paragraph
- [x] R2 abbreviations: "identical-by-descent" (Intro, twice) vs "identity-by-descent" (abstract, Results). Use identity-by-descent, define once
- [ ] R2 figure descriptors: response says "first two figures"; Figure 1 has superpopulations only (R2 explicitly excused Figure 1, so substance is fine -- just reword the response)

### 12d. Verified fixed (no action)
Affiliations 1-4 with countries; Colombia spelling; "analyses.."; "individuals(Figure S7)"; "within-popuation"; reference 31; GitHub link; genome build; unadmixed PEL citation; LD-based HapMap maps; masking; sex-bias removed from Intro and Discussion; duplicate S10 paragraph deleted; "more diverse set of archaic segments" survives only inside the comment block. Supplement numbering matches responses for S2, S5, S7, S8, S9, S10.
