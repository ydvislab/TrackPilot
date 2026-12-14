# Paper Improvement Log

Cross-review and rewrite of `paper/main.tex` by GPT through Codex (MCP), requested by the user on 2026-12-13:
GPT reviews as a scholar working across bioinformatics and computer science, then rewrites the manuscript.
Reviewer model: the Codex default from `~/.codex/config.toml` (gpt-6.2-sol), reasoning effort xhigh, read-only sandbox,
a fresh thread for every review. A first attempt with gpt-6-astra crashed inside Codex (memory allocation error).

## Score Progression

| Round | Score | Verdict | Key Changes |
|-------|-------|---------|-------------|
| Round 0 (original, commit e2457a9) | 5/10 | No | Baseline |
| Round 1 (GPT rewrite, audited) | 6/10 | No | Restructured around benefit and losses → panel choice → components → transfer; sequential vs one-round named; "safe" removed; scenario table; method text checked against code |
| Round 2 (GPT revision + Claude edits) | not re-scored | - | One-round results promoted (abstract, §3.2, conclusion); masking and family assignment defined; budget per experiment; provenance separated; decision thresholds separated; imputed-track recital condensed; 7 pages |
| Final (after merge, moved to supplement S2.1, 7 pages) | 6/10 | Almost | Reviewed in a fresh thread; no critical issues |
| Round 4 (Claude edits on the final review's five major points) | not re-scored | - | One-round rows and a large-loss column in Table 1; holdouts, thresholds and A1∧A2∧(A3∨A4) stated; acquisition equation; EIG truncation, CODA adaptation, refit rank reversal and uniform-prior limit explained; association framing of the gap; Table S18 (metadata rules); 7 pages |

## Round 1 Review

<details>
<summary>GPT review (Round 1), verbatim; thread 01a26e05-a2d7-7d91-915a-97ef1fee6e65</summary>

## 1. Score and verdict

**5/10. Ready for submission? No.** TrackPilot addresses a real laboratory decision, and the Siraj results support a publishable claim about improving reporter-effect rankings with a small pilot panel. The current draft leaves readers to reconcile three things that need to be explicit from the start: which predictor is the comparator, which measurements were available when the panel was selected, and what the reported non-inferiority tests establish. The existing results are sufficient to rewrite that argument.

## 2. Summary

TrackPilot uses disagreement among sequence-to-function tracks to choose a handful of variants, then uses their measured reporter effects to calibrate and average the track predictions. On 63 Siraj test loci, eight sequentially selected measurements improved mean Spearman correlation by **0.031, 0.049 and 0.074** across the three availability scenarios, and the existing one-round results show similar mean accuracy. Kircher supports transfer to a second dataset, while the neuronal results show the boundary of the benefit: small mean differences from weak defaults coexist with substantial losses in some regions.

## 3. Logic map

Line numbers refer to [paper/main.tex](<C:/Users/ASUS/Documents/ChatGPT/Bioinformatics/AuraGenome-V/paper/main.tex:48>). I checked the two included tables, the supplementary material where the main text refers to it, and the layout of all eight compiled pages. The numerical judgments below use the reported analyses. [Table 1 source](<C:/Users/ASUS/Documents/ChatGPT/Bioinformatics/AuraGenome-V/paper/table1.tex>) · [Table 2 source](<C:/Users/ASUS/Documents/ChatGPT/Bioinformatics/AuraGenome-V/paper/table2.tex>) · [Supplementary source](<C:/Users/ASUS/Documents/ChatGPT/Bioinformatics/AuraGenome-V/paper/supplement.tex>)

| Section | Job and actual claim | Where the argument breaks |
|---|---|---|
| **Abstract, 48–63** | Establish the track-choice problem, introduce TrackPilot and state the strongest supported result. It reports positive mean gains from the first measurement in Siraj, corroboration in other settings and a near-flat neuronal mean. | **49–52:** Define a track and name the endpoint as reporter-assay variant-effect ranking. The missing gap is how to use a handful of labels when track relevance is unknown and track scores are on different scales. **52–56:** The headline estimates come from sequential acquisition. Readers who later encounter the one-round tool can easily attribute those estimates to it. Name the mode or use the existing one-round estimates. **53–54:** “Mean accuracy” precedes the metric and can sound like a result established at every budget. Keep the positive point estimates and identify them as mean Spearman correlations. **56–60:** The list of checks interrupts the main result. Group the strongest corroboration and give the neuronal boundary in one direct sentence. If retaining 0.011, make clear that it describes scenario-level means over the evaluated budgets. |
| **Introduction, 71–111** | Show why a laboratory needs assay-specific adaptation, why few-label inference is hard and what the method contributes. | **72–80:** The text moves from thousands of outputs to about a thousand without identifying the CAGE, DNase and ATAC subset. Define those readouts and distinguish them from MPRA reporter activity early. The 2019 CAGI5 citations identify the benchmark, while the AlphaGenome performance statement needs a direct attribution to the benchmark comparison that supports it. The visualization-tool and AlphaGenome 2 detours arrive before the laboratory decision is clear. **81–88:** Give a source or an analysis pointer for the 1st–27th ranks and PKLR sign figures, identify the five elements, and define “significant variants” and what the 0.69–0.85 range spans. These numbers motivate track choice. The evaluated endpoint later is rank correlation, so do not make sign recovery the promised payoff. Frame the genome-wide profiling requirement around the cited adaptation procedure. **90–97:** The question changes from selecting a winner to improving an ensemble. Set the prediction objective first, then explain why uncertain calibration and redundant tracks motivate averaging. Distinguish a budget of 8–16 variant measurements from the total number of physical constructs or controls. **99–109:** “Safe,” “however few” and “even when no track follows the assay” suggest a general performance property. Set up the empirical questions of average gain, small-budget non-inferiority and per-unit losses. The prior is concentrated on an anchor only when one exists, and the acquisition rule is a disagreement heuristic related to Box–Hill. **109–111:** Replace the defensive development lead-in with the main result and the neuronal boundary. Describe the earlier base-model exposure once under Evaluation and Limitations. |
| **Methods opening and Figure 1, 112–127** | Make the track-choice problem and workflow tangible. The figure shows full-element track disagreement and an illustrative update loop. | **117–125:** Panel a uses a real element with proxy tracks and panel b draws a schematic with matched tracks. Mark that change clearly. Panel b combines the repeated *measure and update* loop of sequential evaluation with brackets for the one-round CLI. Show predicted outcomes inside `suggest` and one observed batch between `suggest` and `predict`. Explicitly cite Figure 1 from the problem statement. |
| **Problem setting, 129–137** | Define inputs, measurement budget, prediction target and comparator. | **131–135:** Use \(T\) generically and give 1,018 as the AlphaGenome candidate count before masking. Distinguish all candidate variants, the eligible measurement pool, the selected pilot panel and the evaluation variants outside the pool. The tool predicts beyond the panel, while the benchmark scores a specific subset. **135–137:** “Scaled tracks” needs an exact recipe. Say whether the default uses raw scores after SD scaling or transformed scores, how the anchor is constructed from those scores, and which tracks enter the all-available-track mean after masking. |
| **Track model, 139–170** | Explain how a track becomes a hypothesis and how measurements update the ensemble. The Gaussian integrations are tractable at fixed preprocessing and scale. | **141–146:** The notation overwrites raw and transformed values. State the preprocessing order, the variant set used for scaling and the treatment of zero medians or zero-variance tracks. Specify that the label transform uses the observed panel and say how it is handled with no labels or with fabricated labels. **149–159:** Explain the rationale for the three components where they first appear. The transform compresses heavy tails, the slope prior discourages sign reversals with very few labels, and the shared residual lets measurements update a correction drawn from other tracks. Define the anchor before the residual projection and specify what \(F\) contains, including how its rank is handled when fewer than 20 components are available. State the conditional independence assumptions. **158–170:** The method estimates \(s\) and the transform from the panel. Describe the weights as plug-in Bayesian model weights and write the likelihood conditional on those fitted quantities. Specify the reporting rule after averaging: inverse-transforming the transformed-scale mean gives a ranking score, while the original-scale posterior mean is a different quantity. Spearman is invariant to a common monotone back-transform, so the reported ranking results do not depend on that distinction. |
| **Prior, 172–179** | Explain how biosample metadata and prediction redundancy determine prior mass. | **174–176:** “Strong default” needs evidence or can simply be “label-free default.” The default is an external comparator, while the anchor is an extra hypothesis derived from an eligible default. State the rule for Kircher proxies and state explicitly that the unprofiled model uses single-track hypotheses with the anchor absent. **177–179:** Define the correlation used for clustering, the prediction vectors on which it is computed, and whether clustering is recomputed after masking. Give the family and within-family mass rule for both anchor states. |
| **Panel selection, 181–190** | Give the acquisition score and explain how it is used sequentially or in one round. | **183–187:** The objective ranks queries by between-hypothesis variance. Explain why distinguishable predictions make a measurement informative, and describe it as a predictive-mean disagreement heuristic. Its connection to Box–Hill is straightforward under a common, candidate-independent predictive variance. The fitted model generally has track- and variant-dependent uncertainty, so the rule has no demonstrated optimality for information gain or downstream Spearman. **187–190:** Specify the exact first-step predictions and the scale of the fabricated outcomes, what is updated after each fabricated outcome and when the real panel is used to fit the model. State which mode supplies the main tables and tests. Describe eight as the software default and main evaluation budget. |
| **Model development, 192–212** | Document the comparator, selection rule and scope of the held-out evaluation. | **195–200:** “Without its three components” obscures that the base model retains the anchor’s positive slope prior. The zero-centred slope prior applies to single tracks. Supplementary Table S1 also distinguishes formal earlier tests from the Siraj two-measurement observation. **202–209:** “To remove these failures without overfitting, we first…” reads as a progress report and promises more than the split can establish. Lead with the development objective, constraints and frozen configuration. Identify the neuron constraint as unprofiled, the objective as a mean across the three Siraj scenarios, and point to the supplementary tie rules. The supplement shows that the Kircher development runs were outside the selection rule. **210–212:** The key provenance fact is already here. Give it once, prominently, in Evaluation: new-component fitting and selection excluded the test units, and aggregate results from the earlier base-model analysis informed development. |
| **Implementation, 214–220** | Establish what a laboratory supplies, what the two commands return and runtime after scoring. | **216–218:** State the required variant identifiers, score matrix, biosample metadata and measured-panel input to `predict`. Explain how labels reconnect to the suggested variants. **219–220:** Tie the roughly five seconds per command to the precomputed 34-MB example and identify the CPU if recorded. Keep this boundary when repeating the runtime in Discussion and Conclusion. |
| **Datasets, 222–247** | Establish the assay targets, data hierarchy and prediction sources. | **224–228:** “Matched tracks are … the proxy” collapses two biologically distinct categories. Give the human and mouse counts by experiment and region, and state how the available proxy is used in each scenario. **229–235:** Define MPRA at first use, give the outcome scale per dataset where known, and explain how tiles and experiments map to regions. The Kosicki design is sampled transversions, unlike the complete substitution designs described immediately above. **236–247:** Expand the assay abbreviations and define the score as the alternate-minus-reference log-signal change, including aggregation and any strand rules used. Give metadata rules or a precise pointer for related tracks. In AlphaGenome 2, distinguish model-scoring conditions, observed/imputed track status and the variant panel \(S\). Explain that observed/imputed describes the provider’s track annotation and that the input to TrackPilot is predicted scores in both cases. |
| **Evaluation, 249–279** | Make the benchmark reproducible and separate frozen decision rules from descriptive comparisons. | **252–256:** Related-only removes matched tracks and retains other candidates as well as related tracks. The related tracks define the default. Unprofiled removes both matched and related tracks where such lists exist. State separately how Kircher’s proxy-available and proxy-hidden variants map to those scenarios. **257–260:** Spell out the aggregation from variant-level ranks to experiments or tiles, repeats, cells and units. Clarify how ties, constant predictions and any pool too small for the requested \(k\) are handled. Define the reported budget grid and distinguish pointwise two-sided intervals from the one-sided decision bounds. **261–274:** “No Enformer prediction and no mouse-cell experiment entered development” is too broad alongside Supplementary Table S1, which reports earlier base-model analyses in both settings and lists mouse failures among the motivations. Qualify the claim to new-component fitting and selection. Name V1 as **unprofiled** and give the exact V2–V4 decision thresholds, including V2’s upper bound on the fraction of loci with \(\Delta\rho<-0.05\). “Not below” in V3/V4 describes a \(-0.02\) non-inferiority test, not the tested null of a zero difference. Move the AlphaGenome 2 decision rule here. Distinguish reporter-label access from foundation-model training-window exposure. **275–279:** Define “largest predicted effects” precisely. Make explicit which comparisons hold inference fixed, which hold the panel fixed, and which rerun both. Name the best single track as a test-label-selected reference and specify the level at which it is chosen. |
| **Results — Worked example, 284–307** | Illustrate how the method responds to measurements and distributes posterior mass. | **287–293, 299–303:** Figure 1a uses all variants with proxies available for display, while Figure 2 scores the held-out subset of one repeat with proxies excluded from candidate fitting. The change from **0.35/0.65** to **0.393/0.689** needs that explanation at the cross-reference. Name sequential acquisition in the caption. **299–307:** The example currently displaces the primary result and reads partly as a demonstration judged against the withheld proxy predictor. Give it the job of illustrating adaptation and averaging. Keep the 0.689 reference and the seventh-to-eighth measurement dip. **304–307:** Track-family names describe informative predictors. The neural-crest lineage aside invites a biological interpretation the example cannot establish. The quarter of posterior mass held by the top four families is the useful explanation. |
| **Results — Comparison with the default, 308–348** | Establish average benefit, uncertainty, small-budget behavior and local losses. | **311–324:** Figure 3d is **unprofiled**, while its caption says only matched tracks were hidden. Table 1 omits the panel mode. **332–340:** Lead with the practical eight-measurement result, then give the low-budget evidence. Distinguish every positive mean from pointwise intervals that exclude zero. Identify the scenario behind the **9/63**, **1/63** and zero loss counts. Cite V2’s one-sided lower bound and harm-rate upper bound separately. **342–348:** “The same held” suggests Kircher has the same inferential support as Siraj. Keep the positive means in both scenarios and the profile-available interval that crosses zero. In neurons, replace “the measurements did not identify a better track” with the measured finding about the ensemble’s improvement over the default. Report V4’s mean and bound beside **20/80 regions** losing more than 0.05. |
| **Results — Gains with more measurements, 350–358** | Quantify the dose response, the improvement over the base model and the gap to a retrospective reference. | **352–355:** The phrase “largest where the default was weakest” holds across the availability scenarios of the positive datasets. The neuron results show why it fails as a general explanation. Put the eight-measurement comparisons here once, or merge this paragraph with the preceding subsection. **355–356:** Attach V1 and the 0.063 two-measurement comparison to the unprofiled scenario. **356–358:** Keep the absolute correlations and **39–50%** gap closure. Explain that the denominator is the observed gap to a single track selected with evaluation labels. It is an informative reference, with selection optimism, and has no status as a ceiling for an ensemble. |
| **Results — Choice of variants, 360–376** | Identify the value of targeted measurements and connect the main experiment to the shipped workflow. | **362–364:** “Mattered at least as much” compares same-inference panel swaps with ablations that change both inference and selection. Report their measured contrasts without treating them as a decomposition. Attach the 12–16 versus two comparison to Siraj, its scenario-specific mean curves and the crossing criterion. **365–366:** The 0.008 result belongs beside the primary outcome, with its scope and direction. At \(k=8\), sequential minus one-round is **−0.001, +0.005 and +0.006** across Siraj scenarios. This directly supports the practical workflow. **368–372:** Table 2 should state the direction of subtraction, the sequential TrackPilot comparator and where the same-panel rule applies. S6 supplies intervals for the AlphaGenome comparisons it covers. |
| **Results — Ablations and simpler baselines, 378–386** | Show which design choices matter at tiny budgets and how performance compares with ordinary regression. | **380–384:** “Each … contributed” overstates uniformity. Reverting the single-track slope prior costs **0.043** in the unprofiled two-label setting, while Table 2 gives **−0.001** for full minus ablated in the profiled eight-label setting. Explain the different regimes. Rename “without the slope prior” to “base single-track slope prior” and state that these are pipeline ablations with their own panels. **384–386:** Attach the ridge and LASSO comparisons to the same panels and say how a constant fit was scored. Explain the affine re-fit through Spearman: positive slopes preserve ranks, negative slopes reverse them, and a constant fit ties the rankings. Preserve the reported drops and the two-label cross-validation degeneracy. |
| **Results — Other models and species, 388–410** | Test whether the frozen method carries across candidate sets, training exposure and assay systems. | **391–394:** Methods should give the AlphaGenome 2 setup and exact decision rule. A3 requires a mean gain of at least **0.03** in the unprofiled setting at \(k=8\), and A4 tests a positive gain in related-only at \(k=16\). The overall rule was A1 and A2 and at least one of A3/A4. Results can state directly that all four passed. **395–401:** The same-locus comparison is valuable as a sensitivity to candidate sets. Attribute the smaller unprofiled gain and lower single-track reference to the tested configurations descriptively. The two configurations differ in foundation model, candidate count and candidate composition. Identify the precise scenario for the **−0.006** one-measurement result with imputed tracks. **403–410:** “First … second … third” lists runs instead of explaining what each checks. Give each its question: overlapping training windows, a different predictor, and human proxy tracks for mouse-cell assays. Use “checkpoints excluding overlapping training windows,” consistent with Methods. Specify the scope of the **−0.025** and **−0.002** summaries and retain the Enformer neuron result of up to **−0.018**. |
| **Discussion, 413–447** | Explain when the approach helps, why the design is plausible and how far the evidence extends. | **415–422:** The narrative starts with a one-round protocol while its supporting evidence defaults to sequential panels. Bring the existing one-round evidence into the same paragraph, and bound runtime to a precomputed prediction table. Specify that the method borrows track predictions and requires only the pilot labels for assay adaptation. **424–431:** Replace “the protocol is also safe” with the dataset-, scenario- and budget-specific findings. “This held from the third measurement” conflicts with **−0.002** in the previous section. The prior cannot account for staying close to the default in the unprofiled setting, where the anchor is absent. Use the low-budget ablation to support the slope-prior explanation, with its scope. **433–439:** State the informative-candidate interpretation as an interpretation of the observed pattern, and keep transfer to patient-derived lines in Limitations. Report the two AlphaGenome defaults as close in these candidate sets, and treat broader AlphaGenome 2 condition scoring as an open question. **441–447:** Put the real scope limits here: retrospective panels, artificial masking, earlier base-model exposure, single substitutions and limited region length, moderate absolute correlations, and the AlphaGenome 2 condition set and training-exposure scope. Qualify the Enformer/mouse development statement as above. |
| **Conclusion, 450–454** | Close with the supported practical capability. | **452–454:** “Which tracks to trust for its own cell type” gives posterior weights a biological and deployment meaning beyond the data. Close on adapting **the ranking of reporter-assay variant effects** from a small panel, and give the two-command workflow with precomputed scores. The current ending is positive in form. The issue is the scope of the promise. |

## 4. Strengths, ranked

1. **The primary comparison answers a real decision.** A laboratory can use a metadata-based mean without measuring variants. The paper evaluates against that option in each track-availability scenario, and reports absolute correlations, paired gains and unit-level win counts. At eight measurements, all three Siraj two-sided intervals exclude zero.
2. **The panel comparisons address whether the measurements are worth choosing.** Random and largest-effect panels share TrackPilot’s inference, and the one-round comparison directly connects retrospective sequential acquisition to a workflow a lab could order in one batch.
3. **The evidence includes a meaningful boundary case.** Neurons show that weak defaults can coexist with negligible mean gains and consequential local losses. Reporting those losses makes the paper more informative for a laboratory deciding whether the method fits its assay.
4. **The frozen-method checks probe different sources of fragility.** The second assay dataset, alternate model outputs, overlapping-window exclusion and mouse-cell experiments with human proxies each test a distinguishable aspect of transfer. The AlphaGenome 2 experiment is especially useful because the candidate selection and decision rule were recorded before test scoring.
5. **The method is computationally practical and inspectable.** The likelihood integrates the Gaussian terms analytically at fixed scale, and the CLI works from an existing prediction table. The example usefully shows that improved predictions can retain weight across many families.

## 5. Weaknesses and fixes, ranked

### Critical

1. **The main estimates and the practical protocol are presented as if they were the same experiment.** Figure 1b visually merges them, Table 1 leaves the mode implicit, and the Abstract and Discussion carry the ambiguity forward. **Fix:** Name sequential acquisition in the main tables, captions and test descriptions. Promote the existing one-round Siraj results from S5 to the primary Results paragraph. At \(k=8\), the one-round means are **0.495, 0.446 and 0.444**, versus sequential means of **0.495, 0.451 and 0.450** at the displayed precision. Give both modes a defined place in Figure 1b.
2. **The safety claim exceeds the estimands.** Positive mean differences, mean non-inferiority and a bound on the fraction of harmed loci answer different questions. The neuronal **+0.004** mean and V4 pass coexist with **20/80** regions losing more than **0.05**. **Fix:** Use the stated non-inferiority thresholds for the prespecified decisions, report the observed per-unit losses beside them, and use the full strength of the positive Siraj evidence. Remove “safe” and the general promise at any label budget.

### Major

1. **The comparator and anchor are hard to reconstruct.** The prose interchanges defaults, anchor hypotheses, matched tracks and proxies, especially on Kircher. **Fix:** Add one compact scenario table before the model. Give each row the retained candidates, the exact label-free comparator and the presence or absence of an anchor. State the scaling and averaging order once.
2. **The acquisition and inference descriptions overstate their formal interpretation while leaving operational details implicit.** **Fix:** Describe predictive-mean disagreement and Gaussian conditioning with plug-in scales. Write the pseudolabel loop, the first-step rule and the final back-transformation explicitly. Use the actual acquisition objective as the method claim.
3. **The test provenance and decision rules are scattered.** **Fix:** Put V1–V4 and the AlphaGenome 2 rule in Evaluation, alongside one sentence explaining which prior results informed development and which data entered component selection. Put exact estimates and bounds in Results. Report the Wilcoxon test as paired rank-based evidence and mean differences as effect sizes.
4. **The biological motivation is broader than the endpoint.** The PKLR sign example and patient-derived line motivation make the stakes concrete, but the evaluation tests ranking of reporter effects. **Fix:** Open with the mismatch between a cell’s reporter assay and model tracks for related readouts and biosamples. Use the sign example to establish sensitivity to track choice. Keep conclusions about performance tied to reporter-effect ranks.
5. **Experiments need distinct argumentative jobs.** The worked example comes before the main evidence, “Gains” repeats “Comparison,” and the final Results subsection reads as a run list. **Fix:** Organize Results around mean benefit and losses, the one-round panel and acquisition, model components, and transfer. Use the worked example to explain the mechanism after the core result.
6. **The explanations of weak defaults and model transfer go beyond the comparisons.** Low default accuracy leaves room for improvement only if the candidate predictions contain recoverable assay signal. The data are consistent with that interpretation, and the neuronal data give the important counterexample. **Fix:** Use that interpretation in Discussion, keep the absolute correlations visible, and describe AlphaGenome 2 outcomes for the tested candidate configurations. Preserve every adverse number.

### Minor

1. **Remove defensive and procedural phrasing.** Replace “Because claims of safety are easy to overfit” and “To remove these failures without overfitting” with the factual selection and timing statements. Replace “the frozen method held” with the exact decision or estimate. Read sentences such as “although only 47 tracks” for rhetorical concession and keep the count where it explains the experiment. Keep the genuine uncertainty in the Kircher intervals and neuronal results.
2. **Standardize captions and test language.** Define \(\Delta\rho\), budget \(k\), direction of subtraction, denominator of the win count, and the distinction between pointwise intervals and one-sided bounds. Prefer “held-out evaluation variants” and “test loci” where the two levels might otherwise be confused.
3. **Trim repetition to meet the page limit.** The current PDF is eight pages. Oxford’s Original Paper guidance says **up to seven pages**. The duplicate Results and Discussion recaps, the development chronology and repeated caption definitions offer room to recover a page while retaining the numerical results. [Bioinformatics author guidelines](https://academic.oup.com/bioinformatics/pages/author-guidelines)

## 6. Proposed rewrite outline

The following paragraph order keeps the headline comparisons in the main text and preserves the full reported values in the existing figures, tables and supplement.

| Section | Paragraph | Point |
|---|---:|---|
| Abstract | 1 | A handful of targeted reporter measurements can improve variant rankings when the best combination of available tracks is uncertain, as shown by the Siraj gains, the Kircher check and the neuronal boundary. |
| Introduction | 1 | A lab wants to rank substitutions in one element and cell type, while available sequence-to-function tracks describe multiple readouts and biosamples. |
|  | 2 | The metadata default is a sensible starting point, and the rank and PKLR examples show how much the choice of tracks can matter. |
|  | 3 | Sparse labels, heterogeneous score scales and correlated outputs motivate a disagreement-selected pilot and calibrated averaging, with the strongest Siraj result giving the expected payoff. |
| Methods — Problem and scenarios | 1 | Define the target reporter effect, candidate variants, pilot and evaluation sets, then give each scenario’s candidates, default and anchor. |
| Methods — Inference | 1 | Explain the raw score, preprocessing and affine calibration priors on the transformed scale. |
|  | 2 | Describe the family prior, shared residual, plug-in likelihood and back-transformed prediction. |
| Methods — Acquisition and implementation | 1 | Define the disagreement score and show how sequential evaluation and one-round suggestion use it. |
|  | 2 | Specify the two-command interface and report the measured runtime from a precomputed score table. |
| Methods — Data and evaluation | 1 | Identify the assay endpoints, data hierarchy and score sources, including the proxy assignments and AlphaGenome 2 candidate set. |
|  | 2 | Define paired splits, aggregation, uncertainty intervals, comparators and the single-track reference. |
|  | 3 | Describe the base model, frozen development rule, earlier exposure, V1–V4, the AlphaGenome 2 decision and the training-window check. |
| Results — Benefit and losses | 1 | Lead with the Siraj eight-measurement means, gains, intervals and gap closure, then report the low-budget results and the V2/V3 loss counts. |
|  | 2 | Give the Kircher gains and intervals alongside the neuronal means, V4 bound and region-level losses to establish where the primary pattern carries. |
| Results — Panel choice and mechanism | 1 | Show the same-inference comparisons against random and largest-effect panels and give the actual one-round results next to the sequential estimates. |
|  | 2 | Use IRF4 to illustrate label-by-label changes, distributed posterior mass and the relation to both available and withheld reference predictors. |
|  | 3 | Report the base-model and component ablations, including V1 and the low-budget slope effect, then give the same-panel regression comparisons. |
| Results — Transfer | 1 | Report the AlphaGenome 2 decision, observed-track gains, single-track reference and imputed-track sensitivity. |
|  | 2 | Report the overlapping-window exclusion, Enformer and mouse-proxy checks, including the early losses and Enformer’s neuronal result. |
| Discussion | 1 | Explain the observed pattern in terms of useful signal among candidates and the role of the pilot in learning how to combine them. |
|  | 2 | State the practical scope and limitations of retrospective panels, masked availability, prior exposure, measured endpoints and the tested model configurations. |
| Conclusion | 1 | TrackPilot uses a small targeted panel and precomputed model scores to improve reporter-effect rankings in the settings where the benchmark shows benefit. |

## 7. Terminology table

| Use this term | Definition to use consistently |
|---|---|
| **Track** | One sequence-to-function model output for a specified assay readout and biosample or condition, represented here by its predicted variant-effect scores. |
| **Candidate tracks** | The set of predicted tracks retained for fitting and selection in a specified model and scenario. |
| **Label-free default** | The predictor computed before seeing reporter labels, using the specified average of matched tracks, related tracks, declared proxy tracks in the applicable Kircher cases, or all available tracks. |
| **All-available-track mean** | The mean of candidate-tracks’ scaled scores after the scenario’s masking rule. State the scaling recipe once. |
| **Anchor** | An extra hypothesis constructed from the eligible matched, related or declared proxy mean, standardized as implemented and assigned prior mass 0.95. The anchor is absent in the unprofiled fit. |
| **Matched tracks** | Tracks whose metadata identify the actual target cell line or cell type under the stated matching rule. |
| **Related tracks** | Tracks for other biosamples selected by a predefined metadata relation to the target. They define the related-only default. |
| **Proxy tracks** | Tracks explicitly substituted for absent exact matches in a named evaluation, such as the melanocyte and SK-MEL-5 tracks for SK-MEL-28. |
| **Availability scenario** | The benchmark’s rule for track retention, with three standard settings and explicitly named Kircher proxy variants. |
| **Profiled** | Candidate tracks are retained, and the matched mean supplies the default and anchor. For Kircher units with absent exact matches, use **proxy-available**. |
| **Related-only** | Matched tracks are hidden, related and other eligible tracks remain candidates, and the related-track mean supplies the default and anchor. |
| **Unprofiled** | Matched and related tracks are hidden, the remaining-track mean supplies the default, and the anchor is absent. For Kircher’s distinct masking rule use **matched/proxy-hidden**, as appropriate. |
| **Pilot panel \(S\)** | The \(k\) selected variants to measure. Use **measurement pool** for eligible variants and **AlphaGenome 2 condition set** for the biosamples chosen for model scoring. |
| **Sequential panel** / **one-round panel** | Sequential selection reveals each real measurement before the next choice. One-round selection fixes all \(k\) variants before any real pilot measurement, using the stated provisional predictions. |
| **Base model** | The frozen TrackPilot comparator with raw-scale fitting, the zero-centred single-track slope prior and no shared residual, retaining the base anchor prior where applicable. |
| **Evaluation unit** | The cluster used to summarize and resample performance. It is a Siraj locus with both cell types averaged, or a region with the relevant experiments or tiles aggregated for Kircher, mouse and neuron datasets. Give the exact aggregation order in Methods. |
| **Gain in Spearman correlation, \(\Delta\rho\)** | The paired difference in held-out variant rank correlation, with the comparator explicitly named and aggregation performed at the stated unit level. |

## 8. Visual and layout review

- **Figure 1, p. 2.** The track-disagreement scatter is legible and the proxy colors are useful. The schematic has the most important caption–figure mismatch: the orange “repeat \(k\) times” arrow crosses the real-measurement step while the brackets imply the batch CLI. Redraw the loop inside `suggest`, then show the real measurements entering `predict`. Add an explicit Introduction citation. The figure currently appears on p. 2 before its first explicit in-text cross-reference from the worked example’s caption.
- **Figure 2, p. 5, first cited p. 4.** The three panels are readable at the rendered size. The numbered points and weight-ratio bars do useful work. State that the example is sequential, distinguish the complete-element point cloud from the evaluation subset used in panel c, and explain the baseline differences from Figure 1a. The caption and text should name exactly the same hidden proxy set.
- **Figure 3, p. 5, first cited p. 4.** The common vertical scale makes the neuronal comparison easy and should be retained. Make the random-panel line darker, state that the shaded band is pointwise and identify the budget spacing if retained. Panel d’s headline says **unprofiled** while its caption specifies only that matched tracks were hidden. Identify the acquisition mode in the caption.
- **Table 1, p. 6, first cited p. 4.** The numbers are legible and consistently aligned. Move it closer to the opening Results paragraph. Label the acquisition mode, use “units improved” for the win count, and flag the Kircher proxy convention on the relevant row or in a short footnote. Keep the negative values and the intervals.
- **Table 2, p. 6, first cited p. 5.** The grouping is clear once the reader knows which factor is held fixed. Label the comparator as sequential TrackPilot, define parenthetical counts in the heading or a short note, and visually distinguish the absolute-\(\rho\) rows from the differences. Moving the regression and dash explanations into footnotes would shorten the caption.
- **Overall PDF.** The main text and floats are readable. Figures 2 and 3 occupy the upper part of p. 5, with both tables deferred to p. 6. Putting the primary table before the worked example would improve the reading order. Page 8 is references only and has substantial unused space in its right column. The p. 1 grey template block and blank running-header fields are visible and worth checking against the intended submission build. :codex-file-citation{path="C:/Users/ASUS/Documents/ChatGPT/Bioinformatics/AuraGenome-V/paper/main.pdf" purpose="source"}

## 9. Missing references

- **Anders Krogh and Jesper Vedelsby, “Neural Network Ensembles, Cross Validation, and Active Learning,” *Advances in Neural Information Processing Systems* 7, NIPS 1994.** Cite at lines 90–97 or 183–187. It directly precedes the use of predictive disagreement to query labels for continuous-output ensembles and helps place TrackPilot’s contribution in the genomic setting and its calibration scheme. [Proceedings paper](https://proceedings.neurips.cc/paper_files/paper/1994/hash/b8c37e33defde51cf91e1e03e51657da-Abstract.html)
- **Fumitaka Inoue et al., “A systematic comparison reveals substantial differences in chromosomal versus episomal encoding of enhancer activity,” *Genome Research* 27(1), 38–52, 2017.** Cite if the Introduction uses reporter-assay context to motivate why a matching endogenous-track biosample can still be a poor predictor. The paper gives direct experimental support for that distinction. [Primary study](https://pubmed.ncbi.nlm.nih.gov/27831498/)

</details>

### Round 1 fixes

GPT (Codex, workspace-write, thread 01a26e0f-3d80-7da1-9ec7-f8401e472cd0) rewrote `paper/main.tex` following the review above;
its notes are in `paper/REWRITE_NOTES.md`. Claude then audited the rewrite:
- every number in the text was checked against `results/v3/summary.tsv`, `results/ag2/`, Tables 1-2 and the supplement (no mismatch found);
- the method text (prior masses, slope prior, residual construction, one-round loop, no anchor when unprofiled) was checked against `src/trackpilot/core.py`;
- the Kircher development ranks (1st-27th) and the PKLR sign fractions were recomputed from `pilot/results/proxy_select/tracks/`.

Claude made these edits after the audit:
- the abstract and Introduction contrast the one-round and sequential means;
- the Introduction states the strongest held-out result;
- "Section S4" now reads "code listed in Supplementary Section S4";
- the random-panel sentence was clarified;
- the AI-use disclosure now mentions restructuring by ChatGPT and Codex.

The compiled PDF has 8 pages; the main text ends on page 7, and page 8 holds references only.

## Round 2 Review

<details>
<summary>GPT review (Round 2, fresh thread 01a26e25-6000-7a73-9e79-9b8e06ec1a43), verbatim</summary>

## 1. Overall score and verdict

**6/10, weak accept on scientific merit. Ready for submission? No.** TrackPilot makes a credible contribution to few-measurement adaptation of reporter-effect rankings. The main revisions are to report the closest existing comparisons, make the one-round evidence as visible as the sequential results, and resolve the journal’s submission requirements. I treated this as an author-side readiness assessment.

## 2. Summary

TrackPilot uses disagreement among genomic prediction tracks to select variants for a pilot panel, then uses the measured effects to calibrate and average those tracks. In the retrospective Siraj benchmark, eight sequential measurements per locus and cell type improved mean held-out Spearman correlation by **0.031–0.074** over the scenario-specific defaults, and one-round panels retained most of those gains. Kircher and AlphaGenome 2 extend the evidence in distinct settings, while the neuronal benchmark shows that a weak default by itself gives little guidance about the benefit of a pilot.

## 3. Ranked strengths

1. **The main empirical result is clear and practically relevant.** On 63 Siraj loci, all three eight-measurement sequential gains have pointwise intervals above zero. Reporting absolute correlations, paired changes, and counts of improved loci gives readers three distinct ways to judge the result.
2. **The design separates several questions that are easy to conflate.** Random and largest-effect panels hold inference fixed. Same-panel regressions hold the selected measurements fixed. The neuronal results distinguish mean non-inferiority from the risk of a substantial loss at an individual region.
3. **The frozen-method checks have distinct evidentiary roles.** The AlphaGenome 2 analysis tests a new source of predictions on the same reporter outcomes under a prespecified rule. The fold analysis checks sensitivity to overlapping foundation-model training windows. Both add information beyond the primary benchmark.
4. **The worked example earns its place.** The IRF4 trajectory shows how family weights move and how ranking accuracy can fall after an additional measurement. The text distinguishes the full-element correlations in Figure 1 from the held-out-subset correlations in Figure 3.

## 4–5. Ranked weaknesses and fixes

### Critical for submission

**C1. The AI-use disclosure needs factual clarification.** The Acknowledgements say Claude helped “draft and edit the manuscript.” *Bioinformatics* permits assistance with code and language correction, requires disclosure and supplementary detail for applicable uses, and prohibits drafting a paper from a prompt. The wording leaves the extent of drafting unresolved. **Fix in `main.tex`:** Specify the tools and the work each performed, distinguishing author-written prose that received editing from any prompt-generated drafting. If prompt-generated manuscript content was used, resolve that with the journal and have the authors independently write the affected material as appropriate. Carry the accurate disclosure into the cover letter and supplement. [Acknowledgements, lines 508–512](C:/Users/ASUS/Documents/ChatGPT/Bioinformatics/AuraGenome-V/paper/main.tex:508) · [Journal AI policy](https://academic.oup.com/bioinformatics/pages/author-guidelines#General-Policies)

### Major

1. **The reported baselines establish gains over the defaults and simple panel rules, but leave the methodological contribution underdefined.** The archived Siraj rows labelled `eig` are within **0.0016** mean Spearman of sequential TrackPilot across all three scenarios at \(k=8\). The rows labelled `coda_avg@0` reach **0.44799** versus **0.45088** in related-only Siraj and **0.44651** versus **0.45029** in unprofiled Siraj. The profiled `metaridge_pilot` row also comes appreciably closer than the all-track ridge row in Table 2. These are more informative about the value of the specific acquisition and adaptation choices. **Fix:** Define the exact protocols, data access, and tuning for these comparisons in §2.5. Add a compact §3.2–3.3 result using the existing paired estimates and intervals. State which advantages are established over simple panel rules and which methods achieve similar accuracy. Update S2’s description of S6 as covering “every comparison.” [Methods, line 285](C:/Users/ASUS/Documents/ChatGPT/Bioinformatics/AuraGenome-V/paper/main.tex:285) · [Results, line 400](C:/Users/ASUS/Documents/ChatGPT/Bioinformatics/AuraGenome-V/paper/main.tex:400) · [Archived comparisons](C:/Users/ASUS/Documents/ChatGPT/Bioinformatics/AuraGenome-V/results/v3/summary.tsv:1555)

2. **The paper leads with the sequential benchmark while the software returns a one-round panel.** The practical result is stronger and more precise than “gave similar means.” At \(k=8\), one-round AlphaGenome gains over the Siraj defaults are **+0.031, +0.044, and +0.068**. The sequential advantage is **+0.005** in related-only and **+0.006** in unprofiled Siraj, with paired intervals above zero. In unprofiled Siraj, losses greater than 0.05 occur at **3/63** loci with one round and **1/63** with sequential selection. **Fix:** Put the direct one-round gains in §3.2 and carry the practical comparison into the abstract and conclusion. Give the paired differences or cite Table S6, and explain the tradeoff between a single assay round and the small mean gain from sequential feedback. Specify that the analysis scores the posterior-average output, and name it in the CLI paragraph because `predict` also returns a fallback ranking. [Software, line 222](C:/Users/ASUS/Documents/ChatGPT/Bioinformatics/AuraGenome-V/paper/main.tex:222) · [Panel results, line 400](C:/Users/ASUS/Documents/ChatGPT/Bioinformatics/AuraGenome-V/paper/main.tex:400)

3. **“Hidden” tracks still influence the primary masking experiment.** The manuscript discloses pre-mask clustering in §2.2, but the abstract and scenario table can be read as if those scores were unavailable throughout. The primary prior inherits the family assignments built from the full catalogue. The stored retained-tracks-only sensitivity gives eight-measurement gains of **+0.0493** and **+0.0737** in related-only and unprofiled Siraj, close to the primary gains of **+0.0490** and **+0.0741**. **Fix:** Define masking as exclusion from the candidate hypotheses, with the primary family assignments learned before exclusion. Report the retained-tracks-only check beside the headline Siraj results and explain which clustering procedure applies when a laboratory lacks the omitted tracks entirely. [Scenario and prior definitions, lines 130–170](C:/Users/ASUS/Documents/ChatGPT/Bioinformatics/AuraGenome-V/paper/main.tex:130) · [Clustering implementation](C:/Users/ASUS/Documents/ChatGPT/Bioinformatics/AuraGenome-V/src/trackpilot/core.py:151)

4. **The evaluation unit, budget, and test provenance need to be explicit at first use.** “Eight measurements” can be read as eight per locus across both cell types, or eight per neuronal region. The fit is per assay experiment or tile. Loci and regions are aggregation units. Also, some final test units had already informed component design through earlier base-model analyses, and AlphaGenome 2 reuses the Siraj outcomes. **Fix:** State in §2.1 and the first result that \(k\) is the budget **per assay experiment or tile**, with Siraj fits made separately by cell type. Define the evaluation set as the fixed complement of the measurement pool and state where nominal budgets are capped by pool size. In the Introduction and §2.5.1, distinguish prior diagnostic use of the units, exclusion from final configuration selection, and the frozen evaluation. Describe AlphaGenome 2 as transfer across prediction sources on the same loci. Define the fold-exclusion procedure separately from the development/test split. [Problem setup, line 125](C:/Users/ASUS/Documents/ChatGPT/Bioinformatics/AuraGenome-V/paper/main.tex:125) · [Evaluation and provenance, lines 272–332](C:/Users/ASUS/Documents/ChatGPT/Bioinformatics/AuraGenome-V/paper/main.tex:272)

5. **The interpretation sometimes goes beyond what the comparisons identify.** The transform, prior and residual ablations reselect the panel, so “the transform added” reads as an isolated fitting effect. The best single track is chosen using evaluation labels in each split, making the 39–50% gap closure relative to an optimistic descriptive reference. V4 is a mean criterion and can pass alongside 20 of 80 regional losses greater than 0.05. A3 combines a point-estimate threshold of +0.030 with a signed-rank test against zero. **Fix:** Describe ablation differences as changes in the full selection-and-fitting procedure. Call the single-track reference “best on the evaluation split” in text and Table 2, and explain why it is particularly optimistic on small neuronal tiles. Define the −0.02 and −0.05 thresholds as separate quantities and give the rationale for the margins. State A3’s two conditions explicitly and describe A1–A4 as a prespecified decision rule. Keep the positive Siraj findings and the neuronal loss counts at their current strength. [Comparators and decision rules, lines 285–326](C:/Users/ASUS/Documents/ChatGPT/Bioinformatics/AuraGenome-V/paper/main.tex:285) · [Ablation results, lines 428–435](C:/Users/ASUS/Documents/ChatGPT/Bioinformatics/AuraGenome-V/paper/main.tex:428)

6. **The submission package lacks a cited software archive and figure alt text.** The abstract and Data Availability point to GitHub. The journal also requires an archive for the submitted software version and test data, and alt text for each main figure. **Fix:** Add the archived release and test-data URLs to Availability and Implementation and identify the version or commit in Data Availability. Add alt text directly below each main caption. The archive link requires an actual deposited release. [Availability, line 61](C:/Users/ASUS/Documents/ChatGPT/Bioinformatics/AuraGenome-V/paper/main.tex:61) · [Data Availability, line 525](C:/Users/ASUS/Documents/ChatGPT/Bioinformatics/AuraGenome-V/paper/main.tex:525) · [Journal author guidelines](https://academic.oup.com/bioinformatics/pages/author-guidelines)

### Minor

- **Abstract and Introduction, lines 48–103.** The Introduction opens on the right task, then detours through readout definitions and the filtered *PKLR* sign result before making the few-label gap explicit. The sign anecdote sets up a second endpoint that the paper never evaluates. Lead with the finite measurement budget and uncertainty about which tracks to trust. Put the track definitions in Methods and retain the *PKLR* numbers in the supplement if the example is kept. The abstract should name the availability scenarios before presenting a three-number comparison.
- **Methods, lines 156–220.** Name the weights as plug-in posterior weights. Explain that the inverse transform returns a ranking score from the averaged transformed-scale prediction and that the first provisional label uses the prior-weighted standardized predictor. The residual construction matches the code, but standard-deviation scaling of an uncentred \(d\) generally gives \(d^\top d\ne n\). Describe the subtraction literally wherever the supplement or software documentation suggests an exact removal of the common direction.
- **Comparators, lines 285–291, and Table 2, lines 389–394.** A genuinely zero fitted slope produces a constant prediction. If the benchmark retains the original default for zero slopes, specify that as a scoring convention. Give the regression penalty grid and tie rule in the supplement. Replace “with sequential TrackPilot as the comparator” with an explicit subtraction direction, and label the slope-prior ablation as **base single-track slope prior**.
- **Development and transfer, lines 296–312 and 441–468.** Condense the development chronology to the constraints, selection rule and provenance. Give each transfer analysis a question. Enformer tests portability across prediction sources, fold exclusion tests training-window sensitivity, and the five mouse-cell regions test human proxies in assays of human elements in mouse cells. The latter is descriptive and the profiled gain is heavily influenced by *ZFAND3*. Preserve the estimates and intervals in the supplement.
- **Discussion and Conclusion, lines 470–501.** Keep the direct statement about the weak neuronal default. The Enformer neuronal results also show that the near-zero AlphaGenome average should not be extended to every predictor. The conclusion introduces no new self-negation. Its final sentence could state what a single measurement round retained on Siraj, with the command names left in Methods.

## 6. Logical-flow check

**As written:** Track rankings vary within an element → a small pilot can distinguish useful predictions → calibrated, family-weighted model averaging turns the pilot into a ranking → retrospective split-pool tests estimate gains and losses → one-round selection makes the workflow practical → transfer and neuronal tests delimit the result.

The weak links are:

- **Track disagreement → useful measurement.** Figure 1a shows variation in *track-level* accuracy after seeing labels. Acquisition uses *variant-level* disagreement before measuring the variant. Make that distinction explicit and use the paired panel experiments as evidence for the latter.
- **Scenario → information available.** “All-available-track mean” refers to the full catalogue in Figure 1a and the retained catalogue in Figure 3. The captions correctly give the different scopes. The same distinction needs to carry through the scenario definitions, the prior and the abstract.
- **Calibration → endpoint.** The model fits assay effects, but the benchmark assesses the ranking of signed effects. Quantitative calibration, identification of the correct tissue, and improvement in biological mechanism are separate questions. The IRF4 family names identify statistical hypotheses whose weights increased.
- **Local ranking → transfer.** The variant split holds back labels within an assayed element. Most transfer checks change the prediction source, track availability, or training-window exposure. The neuronal analysis changes the assay setting as well. Keep those interpretations attached to their respective experiments.
- **Average gain → deployment decision.** The Siraj one-round gain directly supports the software workflow on that benchmark. A positive mean, an interval for the mean, and a bound on the proportion of large losses answer different questions. The paper has the data to keep those distinctions visible.

## 7. Numerical consistency

I checked the displayed effect estimates, intervals, and counts in Tables 1–2 and S5–S6/S11 against the matching TSV rows. The main eight-measurement means and gains, Figure S1 means and improvement counts, and AlphaGenome 2 track totals agree at the displayed precision. Independent rounding explains apparent arithmetic discrepancies such as the rounded Kircher default and gain summing to 0.391 while the absolute result rounds to 0.390.

| Location | Discrepancy or scope correction |
|---|---|
| **Main line 366 and Table S4, V3 unprofiled** | Both print the one-sided lower bound as **+0.013**. `results/v3/summary.tsv` gives **+0.012474**, which rounds to **+0.012**. If S4 uses a separate frozen bootstrap, identify the two sources and keep the prespecified-test value tied to that run. Either value passes V3. |
| **Abstract line 60 and Results line 381** | The largest AlphaGenome neuronal deviation is **−0.011274**, for profiled \(k=16\). “Within 0.011” is a rounded description. Use “within about 0.011” or give the signed endpoint at the displayed precision. |
| **Main lines 450–452, AlphaGenome 2** | Zero losses greater than 0.05 applies across the three observed-track scenarios **at \(k=8\)**. At other budgets there are losses, including **3/63** unprofiled loci at \(k=1,2,3\). Attach the zero-loss clause explicitly to \(k=8\). |
| **Table S9, `decision.txt`, and the AlphaGenome 2 summary** | Some bootstrap bounds differ before rounding. For example, observed A1 is **+0.0274** in `decision.txt` and **+0.02732** in the summary. These produce the same printed value and decision. Identify the decision run as the source of the prespecified bounds. |
| **Main lines 303–309 and supplement S1.2–S1.3** | The compiled S3 shows **35 alternatives plus the base-model row**, with **14** passing the constraints. Say “35 alternatives” in the main text. S1.2 says Kircher was run for every configuration, but S3 shows **five** Kircher dashes defined as “not run.” Correct S1.2. |
| **Supplement S3 scoring and Tables S5/S11 captions** | The S3 scoring formula omits the **+1** pseudocount stated in the main Methods and official scorer specification. Restore it. S5 and S11 display **1, 2, 4, 8, and 16** from the eight evaluated budgets. Call these selected budgets in both captions. [Official scoring specification](https://www.alphagenomedocs.com/variant_scoring.html) |

The aggregate files allow visual checking of the rounded IRF4 figure values. They do not supply the underlying data needed to independently recompute its exact repeat-specific correlations, family weights, or the introductory *PKLR* sign fractions.

## 8. Missing or misplaced references

- **MPRA active learning, Introduction lines 92–98.** Friedman, R. Z., Ramu, A., Lichtarge, S., Wu, Y., Tripp, L., Lyon, D., Myers, C. A., Granas, D. M., Gause, M., Corbo, J. C., Cohen, B. A., and White, M. A. “Active learning of enhancers and silencers in the developing neural retina.” *Cell Systems* 16(1), 101163 (2025). This is a direct experimental precedent for active learning with MPRA, with a different goal of training a sequence model across rounds. [Primary article](https://doi.org/10.1016/j.cels.2024.12.004)
- **Provisional mean labels, Methods lines 215–220.** Ginsbourger, D., Le Riche, R., and Carraro, L. “Kriging Is Well-Suited to Parallelize Optimization.” In Y. Tenne and C.-K. Goh, eds., *Computational Intelligence in Expensive Optimization Problems*, pp. 131–162. Springer, Berlin and Heidelberg (2010). Cite the predicted-mean batch heuristic as a precedent. [Publisher record](https://doi.org/10.1007/978-3-642-10701-6_6)
- **AlphaGenome 2, Methods line 263.** Cite the technical report alongside or in place of the release blog. Gayoso, A., Mottram, A., Karollus, A., et al. “AlphaGenome 2 predicts regulatory activity and variant effects across cell states.” *bioRxiv* (2026), doi:10.64898/2026.11.11.765857. [Official model bibliography](https://www.alphagenomedocs.com/references.html)
- **Citation placement, Introduction line 93.** Kuboyama studies label budgets for selective classification. Use the manuscript’s own track-correlation evidence to support the empirical statement about correlated genomic predictions. [Primary preprint](https://arxiv.org/abs/2609.18622)

## 9. Visual review

I inspected all eight main PDF pages, all twelve supplementary pages, and the three standalone figure PDFs.

- **Figure 1, page 2.** Readable at page width. The proxy points and the two reference lines are easy to locate. The bracket labels under the sequential loop make the CLI appear to execute that loop with real measurements. Label the schematic as the sequential benchmark and make the one-round CLI mapping explicit.
- **Figure 2, page 5.** Shared axes make the size of the neuronal effects easy to compare with Siraj. The small gray lines are harder to distinguish near zero. Increase the random line’s contrast or use a distinct line style. Phrase the caption as a comparison by **panel budget**, with the sequential and random procedures identified separately.
- **Figure 3, page 6.** The three panels work together, and the rounded reference lines agree with the caption and prose. Specify that panel (c)’s \(k=0\) point is the label-free default. State that the families are ordered by posterior weight while the bars show posterior-to-prior ratios. The circled numeral style is consistent, but Figures 1 and 3 reuse numeral 2 for different referents.
- **Tables and page breaks.** The main tables use clear rules and aligned numbers. Tables 1 and 2 would benefit from shorter captions and explicit comparison directions. Results begin on page 4, Table 1 and Figure 2 arrive on page 5, and Table 2 and Figure 3 arrive on page 6. Section 3.4 breaks mid-result between pages 5 and 6, and the Discussion breaks again onto page 7. In the supplement, the held-out-fold heading is stranded at the foot of page 6, and some multi-page tables continue with blank scenario labels. Keep headings with their first rows and repeat scenario labels at breaks. Remove the visible gray logo placeholder and empty issue fields if the template permits.

## 10. Length

**The formatted PDF exceeds the seven-page Original Paper limit.** It runs to eight pages, with page 8 containing only references. The source has roughly **4,000 words of body prose and declarations** by a count excluding captions and references. The abstract is roughly **187 words excluding headings**, above the journal’s recommended **150**, and lacks the standard **Contact** heading. The journal gives about 5,000 words excluding figures as the format-free guide. [*Bioinformatics* author guidelines](https://academic.oup.com/bioinformatics/pages/author-guidelines)

To reach seven pages, shorten the abstract, move the filtered *PKLR* anecdote and detailed development search to the supplement, and collapse the secondary AlphaGenome 2 test-by-test recital into one sentence pointing to S9–S11. If that still leaves a spillover, move Figure 3 and its detailed trajectory together to the supplement. Keep the low-budget losses, neuronal results, and closest comparator estimates in the submission.

</details>

### Round 2 fixes

GPT (Codex, workspace-write, thread 01a26e34-30d1-7153-822e-60c29e4f7724) revised `paper/main.tex` against the Round 2 review.
The "Round 2" section of `paper/REWRITE_NOTES.md` gives its dispositions, number sources and code checks.

Scope decisions:
- C1 (AI disclosure) is left to the authors.
- Major 1 (the EIG, CODA and meta-ridge rows) is left to branch `claude/distracted-williamson-977048`; draft text is in the notes.
- Major 6 (software archive and alt text) needs an actual deposit by the authors.

Claude audited the new numbers against `results/v3/summary.tsv`:
- one-round gains +0.031/+0.044/+0.068;
- sequential minus one-round -0.001/+0.005/+0.006 with intervals;
- losses 3/63 vs 1/63;
- retained-family gains 0.049/0.074.

Claude then made these edits:
- rewrote the abstract, Introduction (problem, gap, idea, result; the AuraGenome and scooby citations restored), a practical Discussion paragraph and the Conclusion;
- removed a duplicated definition;
- corrected supplement S1.2 ("most configurations") and the S3 scoring formula (+1 pseudocount).

The compiled PDF is 7 pages, including references. No third review was run.

## PDFs
- `main_round0_original.pdf`: before the GPT rewrite (commit e2457a9), 8 pages
- `main_round1.pdf`: after Round 1, 8 pages
- `main_round2.pdf`: after Round 2, 7 pages (= `main.pdf`)

## Merge of the baseline branch (2026-12-13)

Branch `claude/distracted-williamson-977048` (b4d2bf8) was merged after the rewrite. It brings:
- the new Table 2 rows;
- supplement Tables S8–S13;
- the AlphaGenome 2 tables, renumbered S14–S17.

Its main-text sentences were carried into the rewritten structure:
- the applicability check;
- families formed from retained tracks;
- the expected information gain, CODA-style and MODEL SELECTOR-style comparators;
- ridge on the residuals of the default;
- the uniform prior;
- the gap quartiles and the direction of effects;
- the Kircher lines without tracks of their own;
- the cross-locus prior.

This addresses Round 2 Major 1. The main text again ends on page 7, but the references run onto page 8 (8 pages in total).

## Moving descriptive results to the supplement (2026-12-13)

At the user's request, passages not needed to follow the main text were moved to the supplement, and repeated
wording was cut, bringing the PDF to 7 pages including references.

Moved to the new supplement Section S2.1 "Further results":
- the applicability-check definition and statistics;
- the CODA/MODEL SELECTOR implementation details;
- the gap quartiles;
- the direction of effects;
- the Kircher lines without tracks of their own;
- the *ZFAND3* note;
- the cross-locus prior.

Moved to Section S1.2: the selection-rule counts (35 alternatives, 14 passing, +0.014).

The main text keeps all the core results, one-round vs sequential, the EIG/CODA/uniform-prior comparisons and the
AlphaGenome 2 tests.

## Final Review (fresh thread 01a26f20-4bea-7202-9f11-a5c5dcfc32ff)

<details>
<summary>GPT review of the final version, verbatim</summary>

## Overall score and verdict

**6/10 — weak accept. Ready for submission? Almost.** TrackPilot has a publishable result on the Siraj benchmark. The retrospective one-round gains are large enough to lead the paper, and the sequential experiments help explain where those gains come from. Before submission, make the evidence for the one-round workflow visible in the main text, fix the scenario and comparator definitions, and revise the discussion of when the method helps.

## Summary

TrackPilot selects a small panel of variants whose predictions disagree across genomic tracks, then uses measured reporter effects to calibrate and weight those tracks. On 63 Siraj loci, one round of eight measurements per cell type increased mean held-out Spearman correlation by 0.031, 0.044, and 0.068 across the three availability scenarios. Sequential gains were positive on Kircher, with clearer evidence when matched or proxy tracks were masked, and the AlphaGenome neuronal benchmark showed little mean change alongside substantial losses in some regions.

## Ranked strengths

1. **A useful result at a practical measurement budget.** Eight variants in one batch recovered most of the sequential gain on Siraj. The paper reports the resulting absolute correlations, the paired differences from sequential selection, and the loci with large losses. That combination lets a reader judge the tradeoff between additional assay rounds and ranking accuracy.
2. **The evaluation distinguishes panel selection from fitting.** Random and largest-effect panels share TrackPilot’s inference, and the regressions reuse its sequential panels. These controls answer more specific questions than a comparison of complete pipelines alone.
3. **The benchmark shows meaningful boundaries.** The neuronal results, fold-exclusion analyses, and five Kircher regions with no exact track match are informative alongside the main Siraj result. The paper reports negative findings and discloses the earlier base-model diagnostics. The AlphaGenome 2 analysis tests a frozen configuration on a substantially different candidate set.

## Ranked weaknesses and fixes

Locations below refer to the submitted [main.tex](C:/Users/ASUS/Documents/ChatGPT/Bioinformatics/AuraGenome-V/paper/main.tex) unless otherwise indicated.

### Critical

None found. The issues below affect interpretation, reproducibility, and presentation. The tracked results support the central Siraj gains.

### Major

1. **The lead result and the main evidence display use different selection modes.** Lines 48–58, 91–95, 313–329, 374–385, and 452–471. The abstract and conclusion lead with the one-round CLI workflow. Table 1, Figure 2, the frozen V1–V4 decisions, and the AlphaGenome 2 tests use sequential selection. Supplement §S2 discloses that the one-round comparisons were added after the frozen tests and reused their test splits.  
   **Fix.** Put a compact one-round \(k=8\) block in Table 1 or at the start of Results, labeled as a retrospective analysis added after the frozen sequential tests. Report the existing one-round gains with their two-sided intervals, **+0.031 [0.019, 0.047], +0.044 [0.030, 0.061], and +0.068 [0.044, 0.093]**, and the corresponding loss counts of **0, 0, and 3 of 63**. Preserve the three signed sequential-minus-one-round differences. The tracked locus results also permit a direct comparison with the simple one-round panel that takes the largest prior disagreements. That comparison gives mean gains of approximately **+0.009, +0.008, and +0.012** for TrackPilot’s one-round rule and would give the batch heuristic its own experimental justification. [One-round result rows](C:/Users/ASUS/Documents/ChatGPT/Bioinformatics/AuraGenome-V/results/v3/summary.tsv:1405) · [Supplement provenance](C:/Users/ASUS/Documents/ChatGPT/Bioinformatics/AuraGenome-V/paper/supplement.tex:190)

2. **The evaluation has three distinct holdouts, and the statistical decisions need clearer interpretation.** Lines 91–95, 114–118, 251–261, 278–309, and 343–360. “Evaluated it once on held-out loci and regions” obscures the distinction between holding out variants within a split, excluding loci from final configuration selection, and excluding windows from predictor training. Earlier diagnostics included later test outcomes. The loss counts are computed after averaging over repeats and, for Siraj, over both cell types. They cannot be read as the risk from a single panel in a single cell type. V4 constrains the neuronal *mean*, alongside 20 of 80 unprofiled regions with a loss larger than 0.05. A3 combines a sample-mean threshold with a signed-rank test against zero.  
   **Fix.** Define the three holdouts together and say that the *frozen sequential decision run* used loci excluded from final configuration selection. Define a large loss as a drop greater than 0.05 in the **unit-averaged** difference at first mention, including in the abstract. Give a brief rationale for the −0.02 mean margin and the 15% loss tolerance. Write the AlphaGenome 2 rule as \(A1\land A2\land(A3\lor A4)\). Describe A3’s +0.043 estimate and signed-rank result as satisfying the prespecified rule. Its two-sided interval of +0.027 to +0.062 leaves population gains below +0.030 compatible with the data.

3. **The acquisition objective and comparator descriptions do not support clean attribution.** Lines 194–203, 263–273, and 382–420. Weighted variance of conditional means measures disagreement among hypotheses. EIG uses their predictive distributions. With different conditional variances, the relationship needs qualification, and the benchmark truncates EIG to the 100 or 300 highest-weight hypotheses. In unprofiled Siraj, those subsets retained as little as 23% and 62% of posterior mass, respectively. The CODA- and MODEL SELECTOR-style comparisons also change the prior, family structure, anchor availability, and selection rule. Likewise, the uniform-prior ablation cannot isolate the matched tracks’ contribution.  
   **Fix.** Give the acquisition score in one equation and describe it as a predictive-mean disagreement heuristic for hypothesis discrimination. Identify the EIG comparisons as truncated and report the observed difference of at most 0.002 at \(k=8\). In Table 2 and the prose, state what each active model-selection adaptation changes. Interpret the smaller gaps for posterior averaging, especially in the masked scenarios, as evidence about the compared pipelines. Rename “without the slope prior” to “base single-track slope prior.” Explain the least-squares result in terms of rank reversal when an estimated slope is negative, and retain the reported losses. [EIG coverage](C:/Users/ASUS/Documents/ChatGPT/Bioinformatics/AuraGenome-V/results/v3/eig_cover.tsv:6) · [Comparator definitions](C:/Users/ASUS/Documents/ChatGPT/Bioinformatics/AuraGenome-V/paper/supp_tables.tex:162)

4. **The Discussion turns an outcome-based association into an explanation of applicability.** Lines 335–341, 430–454, and 467–471. Table S10 stratifies **Siraj** by the gap to a track chosen using evaluation labels. The gap and the gain both subtract the same default, and the oracle maximum depends on the number and redundancy of eligible tracks. That association cannot establish a prospective rule for choosing when to use a pilot. The smaller masked AlphaGenome 2 gains likewise coexist with changes in track count and composition. On profiled Kircher, the +0.034 estimate has an interval of −0.005 to +0.086 and 6 of 11 regions improved.  
   **Fix.** Keep the 39–50% figure and label it as the fraction of the *observed Siraj gap* closed relative to an evaluation-label single-track reference. Restrict the quartile statement to Siraj and describe the AlphaGenome 2 result as transfer across prediction sources on the same assay outcomes. Give each auxiliary experiment a clear purpose in the narrative. Fold exclusion probes training-window exposure, mouse assays probe transfer using human proxies, and neurons show that weak defaults can coexist with little average benefit and appreciable regional losses. In the conclusion, retain positive Kircher point estimates and identify the masked scenario as the stronger evidence. [Siraj gap analysis](C:/Users/ASUS/Documents/ChatGPT/Bioinformatics/AuraGenome-V/paper/supp_tables.tex:465)

5. **The availability scenarios are central to the result, but some definitions are hard to reproduce.** Lines 53–56, 120–142, 215–220, and 233–246. “Only related tracks” can imply that unrelated tracks were removed, though the related-only scenario retains them. The Methods point to Supplement §S4 for metadata rules, but §S4 lists scripts. Table S11 gives some proxy assignments and §S3 lists the AlphaGenome 2 conditions. The complete original-model and Enformer definitions are still hard to recover from the submitted text.  
   **Fix.** In the abstract, say “matched tracks available, matched tracks masked with related tracks available, or both masked.” Specify the matching fields and keywords, exact related biosample lists, proxy assignments, and post-filter track counts in one supplementary table keyed by assay and prediction source. State explicitly that preprocessing can use predictions for all variants, while pilot selection accesses labels only in the measurement pool. Separate the AlphaGenome scoring convention from Enformer’s overlapping-bin aggregation. [Supplement §S4](C:/Users/ASUS/Documents/ChatGPT/Bioinformatics/AuraGenome-V/paper/supplement.tex:281)

### Minor

- **The opening briefly reads like background and the Results occasionally read like a development report.** Lines 49–52, 70–95, and 404–443. Begin with the laboratory’s decision under a small measurement budget. State the contribution as adapting existing tracks and selecting a usable batch, then give the strongest result. Replace the evaluation chronology in the Introduction with the scientific questions the experiments answer. Keep the unfavorable values and explain the behavior they reveal.
- **A few model and software terms imply more than the implementation provides.** Lines 172–190 and 205–211. The residual calculation in the paper matches the code. Since \(d\) is scaled without centering, \(d^\top d\) need not equal \(n\). Describe the implemented rank-one subtraction without calling it removal of the common direction. Call `prediction_checked` a permutation-based fallback at \(P>0.5\), and identify `prediction` as the benchmarked score. The fallback threshold does not establish absence of signal. [Core implementation](C:/Users/ASUS/Documents/ChatGPT/Bioinformatics/AuraGenome-V/src/trackpilot/core.py:218)
- **The paper’s tone is generally direct.** Lines 272–273, 452–454, and 465–471. I found no material stacked hedging or defensive conclusion. Replace the generic instruction to check a new assay with the observed neuronal result and place the prospective validation question in Limitations. In the supplement, “evaluation-label single-track reference” conveys the reason for optimism more cleanly than “a reference that no method can use.”

## Logical-flow check

The argument as written is **uncertain track relevance → discriminate among tracks with a small pilot → calibrate and average tracks → improve within-element rankings → evaluate whether a single batch retains the gains → examine transfer and failure cases**. The main text is readable on its own for the basic method and the Siraj result. The breaks are concentrated at the following transitions.

| Transition | Where the logic or terminology needs repair |
|---|---|
| Motivation → evidence of track heterogeneity | Lines 75–78 cite Figure 1a next to the five-development-element rank range. The figure shows a single IRF4 proxy example. Give the range its own source and introduce IRF4 as an illustration. The claim that labs “would usually average” matched tracks also needs a citation or can be stated as the paper’s chosen default. |
| Availability → baseline | Lines 120–157. “Profiled” can include proxies in Kircher, “related-only” retains unrelated candidates, and the “all-track mean” depends on the mask. Use “all retained tracks” consistently. Distinguish actual absence of exact tracks from simulated removal of matches. |
| Calibration → acquisition | Lines 178–203. Make explicit that the initial disagreement uses standardized hypothesis scores, sequential updates use measured labels, and one-round updates use provisional transformed-scale labels before fitting on the real panel. The back-transformed score supports signed rank comparisons. Calibration of raw effect magnitudes would require a separate evaluation. |
| Results → recommendation | Lines 333–420. The recommendation is for one batch, yet the main controls and curves tell the sequential story first. Lead with the batch result, use same-budget panel controls to establish the value of selection, and use sequential results to quantify the benefit of additional rounds. |
| Worked example → biological interpretation | Lines 390–402. Figure 3 explains how weights and accuracy can move across sequential measurements. The leading families’ biosample labels identify source predictions. State that role explicitly so posterior weight is read as predictive evidence in this split. |
| Transfer → applicability | Lines 425–454. AlphaGenome 2 changes the candidate source on the same outcomes, while the neuronal benchmark changes the assay and candidate-track signal together. Present the observed transfer and loss patterns at their respective scopes. |

## Numerical consistency

I checked both main tables against the tracked result TSVs, along with the supplementary budget, comparator, and AlphaGenome 2 tables. The headline means, comparison directions, counts, and displayed intervals agree at the reported precision, with the exceptions and qualifications below.

- **Wrong figure cited for the loss trajectory.** Lines 347–349 cite Figure S1 for 9 losses at \(k=1\), 1 at \(k=8\), and none from \(k=12\). The counts agree with `summary.tsv`. Figure S1 displays \(k=8\) only. Cite it for that budget and supply a budget-indexed source for the other counts. [Siraj unprofiled result rows](C:/Users/ASUS/Documents/ChatGPT/Bioinformatics/AuraGenome-V/results/v3/summary.tsv:1816)
- **The V3 unprofiled lower bound differs across outputs.** Line 345 and Table S4 give **+0.013** for the frozen decision run. The descriptive `summary.tsv` gives **+0.012474**, which rounds to **+0.012**. The text already names the frozen run, and either value passes the rule. Document why the two runs yield different bounds or identify the frozen decision output as the authoritative source. [Summary row](C:/Users/ASUS/Documents/ChatGPT/Bioinformatics/AuraGenome-V/results/v3/summary.tsv:1817) · [Table S4](C:/Users/ASUS/Documents/ChatGPT/Bioinformatics/AuraGenome-V/paper/supplement.tex:178)
- **Table S8 describes a different score from the named CLI output.** Its caption says the “without offsets” prediction removes fitted intercepts. In the submitted code, `prediction_no_offset` drops both intercepts and the fitted structured residual. Verify the table’s generation path and label the reported contrast accordingly. The numbers alone cannot identify an intercept-only effect. [Table S8](C:/Users/ASUS/Documents/ChatGPT/Bioinformatics/AuraGenome-V/paper/supp_tables.tex:399) · [Prediction code](C:/Users/ASUS/Documents/ChatGPT/Bioinformatics/AuraGenome-V/src/trackpilot/core.py:101)
- **Two apparent discrepancies are rounding or display choices.** The profiled batch and sequential correlations both display as 0.495, while their unrounded paired difference is −0.000595 and correctly displays as −0.001. Table S17 prints the observed AlphaGenome 2 unprofiled \(k=2\) lower endpoint as 0.000, although the TSV value is +0.00016651. If discussing its relation to zero, use another decimal or the unrounded value. [Batch result](C:/Users/ASUS/Documents/ChatGPT/Bioinformatics/AuraGenome-V/results/v3/summary.tsv:1405) · [AlphaGenome 2 result](C:/Users/ASUS/Documents/ChatGPT/Bioinformatics/AuraGenome-V/results/ag2/summary.tsv:57)

The figure values agree with their captions and surrounding prose at the precision shown. The allowed result files verify the 20-repeat IRF4 mean of 0.530. I could check the single-split Figure 3 trajectory and weight ratios against the plotted values, but those aggregates did not let me independently reconstruct that split or Figure 1a’s per-track distribution. I did not rerun the benchmarks or independently reproduce the historical Table S1 decisions.

## Missing references

- **For active learning in MPRA, Introduction lines 83–89.** Friedman, R. Z., Ramu, A., Lichtarge, S., Wu, Y., Tripp, L., Lyon, D., Myers, C. A., Granas, D. M., Gause, M., Corbo, J. C., Cohen, B. A., and White, M. A. (2025). “Active learning of enhancers and silencers in the developing neural retina.” *Cell Systems*, 16(1), 101163. This gives a direct precedent for using informative MPRA measurements to train regulatory sequence models and helps position TrackPilot’s frozen-track adaptation. [Paper](https://doi.org/10.1016/j.cels.2024.12.004)
- **For provisional labels in one-round selection, Methods lines 199–203.** Ginsbourger, D., Le Riche, R., and Carraro, L. (2010). “Kriging Is Well-Suited to Parallelize Optimization.” In Y. Tenne and C.-K. Goh (eds.), *Computational Intelligence in Expensive Optimization Problems*, pp. 131–162. Springer. The Kriging Believer heuristic is a relevant precedent for updating a batch acquisition rule with provisional predictive means under a different objective. [Book chapter](https://link.springer.com/chapter/10.1007/978-3-642-10701-6_6)

## Visual review

- **Figure 1, page 2.** The assay rows and proxy tracks are legible at page width. In panel b, the “repeat \(k\) times” loop passes through “Measure,” while the CLI brackets suggest that `suggest` stops at “Choose.” Give the one-round path its own label or remove the CLI brackets from the sequential schematic. Map the open-circle callouts explicitly to the caption.
- **Figure 2, page 5.** The common vertical scale makes the Siraj–neuron comparison easy to read. The gray random-panel line is faint near the black zero line, especially in panel d. Add a distinct line style. Label \(k\) as measurements per assay or cell type so the axis stands on its own.
- **Figure 3, page 6.** The three panels are readable, and the plotted 0.39, 0.69, and 0.54 agree with the prose after rounding. Replace “masked proxy mean” with “reference mean of the seven excluded proxy tracks” in the caption and text. Use a consistent dashed-reference convention with Figure 2 or label both lines directly.
- **Tables and page breaks.** The two main tables fit the page width and are readable. In Table 2, distinguish dashes for tied tuning errors from unavailable comparisons, and change “all labels” to “evaluation labels” in the single-track reference row. Figure 3 lands a page after its first discussion. The supplement’s long tables repeat column headers, but some continuation pages begin mid-scenario without its name. The title-page gray square and empty Volume/Issue fields look like template placeholders. [Main PDF](C:/Users/ASUS/Documents/ChatGPT/Bioinformatics/AuraGenome-V/paper/main.pdf) · [Supplement PDF](C:/Users/ASUS/Documents/ChatGPT/Bioinformatics/AuraGenome-V/paper/supplement.pdf)

## Length

**Yes.** The compiled main paper is **7 pages including figures, tables, and references**, exactly at the *Bioinformatics* Original Paper limit. The supplementary PDF is **16 pages**. The main paper has no spare page, so the batch result can take space currently used for detailed development history or repeated sequential statistics. [Bioinformatics author guidelines](https://academic.oup.com/bioinformatics/pages/author-guidelines)

</details>

## Round 4 fixes (after the final review; not re-reviewed)

Applied by Claude to the five MAJOR points of the final review, keeping 7 pages; every new number was checked against
`results/v3/summary.tsv`, `results/v3/eig_cover.tsv` and `results/ag2/summary.tsv`.

1. **One-round vs sequential.** Table 1 gains three "Siraj, one round" rows (marked retrospective) and a large-loss
   column; Results 3.1 gives the one-round gains with intervals (+0.031, +0.044, +0.068) and losses (0, 0, 3);
   §3.2 keeps the sequential-minus-one-round differences. The duplicate one-round row left Table 2.
2. **Holdouts and decisions.** The three holdouts are named together; the frozen decision run is placed on the
   loci excluded from configuration selection, the one-round analysis after it. "Large loss" is defined at first use
   (and in the abstract). The −0.02 margin and the 15% tolerance cite their documented rationale (earlier
   preregistration: a quarter of a 0.08 Kircher gain; about one locus in seven). AG2 rule written as A1∧A2∧(A3∨A4);
   A3's interval (+0.027 to +0.062) added.
3. **Acquisition and comparators.** Acquisition score given as Eq. (3). EIG truncation to 100/300 hypotheses with
   its posterior coverage (as little as 23%/62% in unprofiled Siraj, Table S12). The CODA / MODEL SELECTOR adaptation
   is stated (their EIG choice and prior, our likelihood, no metadata). The uniform-prior ablation is said not to
   separate the anchor from the matched tracks. Ablation renamed "base single-track slope prior" (generator). The
   least-squares refit loss is explained by slope-sign reversal.
4. **Discussion.** 39–50% framed against the evaluation-label reference; the quartile result restricted to Siraj
   and framed as association, not a rule; each auxiliary analysis given its purpose; conclusion notes that Kircher
   evidence rests on the masked scenario.
5. **Scenarios.** Abstract wording "matched tracks available, masked with related tracks available, or both
   masked"; label-free preprocessing over all variants stated; AlphaGenome and Enformer scoring separated; the
   metadata rules now point to the new supplementary Section S5 / Table S18 (`paper/track_rules.py`,
   `results/v3/track_rules.tsv`).

Cheap fixes: Fig. S1 cited for k = 8 only; Table 2 reference row "evaluation labels"; Table S7 caption likewise;
Fig. 3 caption "mean of the seven excluded proxy tracks"; Table S8 caption notes that the offset-free prediction
also drops the shared residual. CI now also checks `supp_tracks.tex` and `table2.tex`.

