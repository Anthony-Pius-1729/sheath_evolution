# Decision letter — EVB-26-0496

Received 2026-12-07. Revision due 28-Dec-2026. AE: Fengjie Sun.
Verbatim, as received.

---

Dear Mr. Ior:

Manuscript ID EVB-26-0496 entitled "Contact-Network Remodeling During Bacterial Sheath Contraction Is Associated with Site-Specific Evolutionary Rates in an AFP System" which you submitted to Evolutionary Bioinformatics, has been reviewed.  The comments of the reviewers are included at the bottom of this letter.

Both reviewers recognized the importance of your manuscript with some concerns as well. Therefore, we would like to invite you to revise and resubmit your manuscript to address these concerns indicated by both reviewers. In your resubmission, please please provide a cover letter to explain your point-by-point response to these reviewers. We now look forward to your resubmission.

Your revision is due on 28-Dec-2026.

To revise your manuscript, log into https://mc.manuscriptcentral.com/evb and enter your Author Center, where you will find your manuscript title listed under "Manuscripts with Decisions."  Under "Actions," click on "Create a Revision."  Your manuscript number has been appended to denote a revision.

You may also click the below link to start the revision process (or continue the process if you have already started your revision) for your manuscript. If you use the below link you will not be required to login to ScholarOne Manuscripts.

*** PLEASE NOTE: This is a two-step process. After clicking on the link, you will be directed to a webpage to confirm. ***

https://mc.manuscriptcentral.com/evb?URL_MASK=42b081eaf4304acf92ca737ea92fcdfe


You will be unable to make your revisions on the originally submitted version of the manuscript.  Instead, revise your manuscript using a word processing program and save it on your computer.  Please also highlight the changes to your manuscript within the document by using bold or colored text.

Once the revised manuscript is prepared, you can upload it and submit it through your Author Center.

When submitting your revised manuscript, you will be able to respond to the comments made by the reviewer(s) in the space provided.  You can use this space to document any changes you make to the original manuscript.  In order to expedite the processing of the revised manuscript, please be as specific as possible in your response to the reviewer(s).

IMPORTANT:  Your original files are available to you when you upload your revised manuscript.  Please delete any redundant files before completing the submission.

Because we are trying to facilitate timely publication of manuscripts submitted to Evolutionary Bioinformatics, your revised manuscript should be uploaded as soon as possible.  If it is not possible for you to submit your revision in a reasonable amount of time, we may have to consider your paper as a new submission.

Once again, thank you for submitting your manuscript to Evolutionary Bioinformatics and I look forward to receiving your revision.

Sincerely,

Fengjie Sun
AE Evolutionary Bioinformatics


Reviewer(s)' Comments to Author:

Reviewer: 1

Comments to the Author
I recommend the following revisions in priority order.
01

Test contact-definition robustness.

Recompute remodeling and the corresponding regressions for at least three contact thresholds and more than one eligibility cutoff. Report coefficient changes, confidence intervals, eligible-site changes, and cross-definition correlations.



02

Compare state-specific structural adjustments.

Reconstruct extended-state and contracted-state RSA, WCN, and GNM, then compare their adjusted remodeling coefficients with the archived state-averaged analysis. Clearly identify these as new sensitivity analyses.



03

Account for assembled-interface confounding.

Add physically meaningful covariates describing intersubunit interface involvement, contact abundance, or assembly-state burial. Determine whether remodeling retains an association after these adjustments.



04

Assess spatially structured uncertainty.

Evaluate spatial autocorrelation of residuals and compare uncertainty estimates across sequence-block sizes and defensible structure-aware resampling procedures. Do not interpret nominal bootstrap confidence intervals as fully corrected for structural dependence.



05

Propagate evolutionary-rate estimation uncertainty.

Use posterior rate draws or a suitable simulation-based approach to examine how uncertainty in Rate4Site estimates changes the regression coefficients and interval estimates.



06

Perform regression and influence diagnostics.

Report residual-versus-fitted plots, influential observations, leverage measures, and leave-one-region-out sensitivity tests. Investigate whether the associations are stable to a small number of influential residue positions.



07

Test limited nonlinear alternatives.

Examine a low-complexity spline or another prespecified nonlinear remodeling representation, with model complexity constrained by the effective sample size.



08

Quantify out-of-sample incremental value.

If the authors wish to claim predictive usefulness, compare reduced and full regression models using blocked cross-validation. Report held-out error or predictive \(R^2\) and ensure that feature standardization is performed within training folds.



09

Clarify and validate the Afp3 variable-site bootstrap.

Provide the distribution of bootstrap slope estimates, interval stability under alternative block definitions, and an explanation of the difference between the reported OLS and bootstrap uncertainty estimates.



10

Strengthen structural visualization and provenance reporting.

Map remodeling onto the AFP structures, document reconstruction choices and their sensitivity, and distinguish successfully reproduced inputs from unrecovered historical execution details.

Reviewer: 2

Comments to the Author
The author defines a residue-level contact remodeling index (R_i, one minus the Jaccard
similarity of intermolecular contact sets between extended and contracted sheath structures). The
index is calculated for five sheath proteins from four contractile injection systems. Positional-
orthology screening allowed evolutionary analysis of three proteins: AFP Afp2, AFP Afp3 and
diffocin (223 sites). The question is reasonable and the idea of comparing contact identities
across two functional states is simple and interesting. The manuscript is also unusually
transparent. My concerns relate mainly to how robust the statistical evidence is and to whether
R_i adds information beyond a few readily available structural variables. Most can be addressed
with modest additional analyses or by moderating the wording. I do not think new data are
needed.
Majors:
1. Block resampling of dependent data should typically widen intervals relative to the
independence assumption. In Table 3 and Table S4 the opposite occurs for the key results.
For Afp3, the OLS 95% CI is [+0.198, +0.651] and the bootstrap CI is [+0.281, +0.544].
For the Afp3 variable-site model, the OLS p-value is 0.023 (SE 0.153, giving an OLS
interval of roughly +0.05 to +0.66), whereas the bootstrap interval is [+0.189, +0.490].
The Afp2 lower bound also moves up (+0.201 to +0.229). Because the manuscript
emphasizes the bootstrap intervals for interpretation, this matters. Please explain.
2. Both R_i and site rates are plausibly autocorrelated in three dimensions (interface
regions, domains, terminal arms), and sequence windows do not capture this. The
limitation is acknowledged, but a simple check would help substantially. For example, a
bootstrap or permutation test over spatial clusters (Cα-distance-based clusters or domain
labels) would show whether the Afp3 result survives. If this is not feasible, the Abstract
and Conclusion should state clearly that the intervals do not account for spatial
dependence.
3. R_i is computed from one reference subunit per state with a hard 5.0 Å cutoff, and the
supplementary sweep shows that mean remodeling is cutoff-sensitive (e.g. Afp2 0.49–
0.62). Some “remodeling” will arise from coordinate error, local reconstruction quality
and subunit heterogeneity. A baseline would be informative, for instance the Jaccard
distance between different subunit copies within the same state, or averaging R_i over
several reference subunits. A brief analysis would show how much of the variation in R_i
exceeds within-state variability.
4. The two proteins, Afp2 and Afp3, are non-independent, and they contact each other, so
some contacts may contribute to both R_i values. The Discussion rightly says the
agreement offers limited independent support, but the Abstract and Results still present
“both AFP proteins positive” as a main finding. Please make explicit that the effective
number of independent systems is one, and consider discussing the possibility of shared
contacts.
5. The diffocin interval [−0.173, +0.244] overlaps the Afp2 interval, and no formal
heterogeneity test was done (as the author notes). I would recommend phrasing this
throughout as “not detected/not resolved in diffocin” and avoiding any framing as a
contrast between systems in the Abstract and titles of subsections. The diffocin model
also has high collinearity (WCN VIF 8.4, with negative WCN and GNM coefficients),
which deserves a sentence.
6. Several aspects (the Afp3 and diffocin variable-site checks, dataset definitions) are
described as not recoverable in timing, and an exploratory R2 pyocin entropy diagnostic
preceded the plan. Without a time-stamped record, I suggest using "planned" or
“documented” in place of “prespecified” where it appears, or providing time-stamped
evidence (e.g. repository history).
Minors:
1. The full-model R² is only 0.21–0.23. The title and Abstract should not suggest strong
explanatory power; the current Abstract is mostly careful, but "provides evolutionary-rate
information" could be softened.
2. Figure 3 would be improved by flagging high-leverage points. The final PDF page ("Page
41 of 40") contains a duplicated, overlapping version of Figure 3 and should be cleaned
up.
3. The supplementary note that run_check.py was syntax-checked but not executed should
be resolved before publication, since the package is presented as a reproducibility asset.
