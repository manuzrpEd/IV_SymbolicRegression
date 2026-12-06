Referee Report
Manuscript: "Symbolic IV: Discovering Structural Equations under
Endogeneity"
Recommendation: Reject
1. Summary of the paper's claims
1. The paper proposes Symbolic IV, a symbolic-regression procedure for
   discovering structural equations when regressors are endogenous and
   instruments are available.
2. It searches over a grammar of candidate functional forms and ranks
   them using instrument-based moment restrictions and a GMM-type
   criterion.
3. It develops theoretical results on identification,
   candidate-function comparisons, and consistency under stated
   regularity conditions.
4. It proposes a concordance diagnostic intended to assess whether a
   selected symbolic form is reliable, and studies the procedure in
   simulations.
5. It applies the method to household expenditure and demand-related
   data, as well as an orange-juice demand application, and argues that
   the method can recover interpretable structural relationships.
2. Major concerns
M1. The theoretical results do not establish the validity of the procedure that is actually implemented
The most serious problem is the gap between the theoretical objects and
the empirical algorithm. Theorem 1 is stated for a fixed number of
candidate functions, whereas the implemented procedure allows the
candidate set to grow with sample size, with (K) of order (n^{1/3}).
Theorem 4 establishes function consistency for a different estimator,
under conditions including a Lipschitz constraint and compact support,
rather than for the selected symbolic expression produced by the actual
search routine.

The implementation adds several consequential features that are not
covered by the stated results: local multistart optimization,
sample-quantile spline knots, a pilot weight matrix, clustering, and a
data-dependent candidate-generation and selection process. The
manuscript itself acknowledges that "No result of Section 3 covers the
procedure exactly as it is run." This is not a minor technical
qualification. It means the paper's central theoretical claims cannot be
used to justify the statistical behavior of the procedure presented in
the applications.

What must be fixed: The authors need to state precisely which
estimator the theory concerns and establish results for the estimator
actually used. At a minimum, this requires a formal treatment of the
growing candidate class, the stochastic search procedure, the
data-dependent basis construction, the estimated weight matrix, and the
relevant dependence structure. If that is infeasible, the paper must
substantially narrow its theoretical claims and clearly separate the
proved results from the heuristic algorithm.
M2. The concordance diagnostic is not justified for the implemented statistic
The diagnostic argument relies on Proposition 2(d), which uses an
untrimmed empirical root-mean-square distance between functions and an
idealized Anderson--Rubin-type statistic. The implemented diagnostic is
materially different: it trims the largest 5% of function differences,
winsorizes the weight, and uses a sample-dependent envelope. The
manuscript acknowledges that the triangle inequality used in the
theoretical argument no longer applies to the trimmed statistic, and
that finite-sample Anderson--Rubin undercoverage can occur.

Consequently, the reported 95% concordance reliability should be
interpreted as an empirical frequency in the particular experiments, not
as a general confidence guarantee. This distinction matters especially
because, among the 371 concordant one-regressor runs reported, 131 do
not contain the true functional form among the candidate expressions. A
diagnostic that reports concordance when the true form is absent from
the search class can easily be mistaken for evidence of structural-form
recovery.

What must be fixed: The authors should either derive a valid result
for the exact trimmed and winsorized statistic or present the diagnostic
explicitly as a heuristic, with no confidence-level interpretation. They
should report separately (i) candidate coverage, (ii) selection of the
true form conditional on coverage, and (iii) function-level
approximation or identification. The paper should also provide coverage
and false-concordance rates across designs, including cases in which the
true form is excluded from the grammar.
M3. The exclusion restrictions in the empirical applications are not adequately defended
The empirical applications rely on income-related variables as
instruments for expenditure. In the ENIGH application, wage income is
used as an instrument for expenditure; in the FES application, head
earnings play a similar role. The manuscript establishes instrument
relevance using first-stage statistics, but relevance does not establish
the exclusion restriction (E\(u`\mid `{=tex}Z\)=0).

There are plausible direct channels from earnings to the composition and
allocation of household expenditure that are not mediated solely by
total expenditure. These include labor-supply decisions, household
specialization, household composition, and preferences that may be
correlated with earnings. These concerns are particularly important in
demand and Engel-curve applications, where household heterogeneity and
income-related changes in expenditure composition are central.

What must be fixed: The authors need a substantive institutional
argument for the exclusion restriction in each application, not simply
first-stage evidence. They should discuss plausible violations, provide
sensitivity analyses or alternative instruments where feasible, and make
clear that the method's output is conditional on the validity of the
instruments. If the available instruments cannot credibly support the
exclusion restriction, the empirical claims should be reframed as
illustrative rather than structural.
M4. The estimated weighting matrix appears poorly conditioned, and its behavior is not covered by the theory
The pilot weighting procedure is consequential for the GMM ranking, but
the reported eigenvalue ratios indicate substantial ill-conditioning.
Table 18 reports median eigenvalue ratios of 9.7 under homoskedasticity,
25 under moderate heteroskedasticity, and 161 under strong
heteroskedasticity. Such deterioration can materially affect the
relative scale of moment discrepancies and therefore the ranking of
candidate expressions.

The paper does not establish the theoretical properties of the
sample-quantile spline pilot weight used in the implementation. Nor does
it adequately show that the resulting ranking is stable to
regularization, alternative pilot specifications, or changes in the
conditioning of the estimated matrix.

What must be fixed: Provide a formal justification for the pilot
weight under the relevant design and dependence assumptions, and report
conditioning diagnostics for every application and simulation design.
Include sensitivity analyses using alternative regularization levels and
weighting procedures. The authors should demonstrate that the selected
expressions do not depend materially on unstable directions in the
estimated weight matrix.
M5. Instrument support and the number of free constants can make the moment fit nearly mechanical
The paper's discussion of instrument rank raises a basic concern about
how much identifying content remains when candidate expressions contain
many free constants relative to the number of distinct instrument
values. With (J) discrete instrument values, a candidate containing at
least (J) freely adjustable constants can, in relevant settings, fit the
corresponding moment conditions mechanically. The paper recommends a cap
of (J-1) in its conclusion, but it is not clear that this restriction is
consistently imposed throughout the general implementation.

This issue is especially salient in the Angrist--Krueger application:
there are three instrument contrasts, while some candidate expressions
have four constants. A very good moment fit in such a setting need not
be evidence that the underlying structural form has been discovered.

What must be fixed: State and enforce a clear restriction relating
the dimension of each candidate to the effective rank of the
instrument-induced moment system. Report the rank and number of free
parameters for every selected expression. Provide simulations showing
how the method behaves when the candidate dimension approaches or
exceeds the available instrument rank, and distinguish overidentified
evidence from exact or nearly exact interpolation.
M6. The treatment of clustering and effective sample size is insufficiently justified
The applications contain substantial within-cluster dependence. The
ENIGH sample has 32,007 households but only 9,003 primary sampling
units; the orange-juice application uses 121 weeks. The BIC penalty uses
(\ln {=tex}n), but the manuscript does not provide a convincing
justification for using the raw observation count rather than an
effective sample size or a penalty calibrated to the dependence
structure.

The reported sensitivity analyses also suggest that clustering choices
matter: the selected expression changes in one of 24 ENIGH variants and
three of 22 orange-juice runs. In the orange-juice application,
clustering by week alone may not capture serial dependence or
store-level dependence, depending on the data structure.

What must be fixed: Justify the asymptotic sample size and penalty
under the actual dependence structure. Report results using alternative
defensible cluster definitions and penalties, and explain how the
effective number of independent observations is determined. For the
orange-juice data, assess whether dependence across weeks within stores
requires a richer covariance treatment.
M7. The simulation evidence is too narrow to support broad claims about symbolic structural discovery
The confirmatory simulation evidence is based on only 12 randomly
generated laws after filtering from 1,715 draws. There is only one
search realization per run in the confirmatory analysis, despite the
stochastic nature of PySR and the use of local multistart optimization.
The grammar and search procedure can therefore have a substantial effect
on the results, but search variability is not adequately characterized.

Moreover, the reported comparisons do not establish that the proposed
procedure is superior to simpler alternatives. The templates alone
recover 68% of textbook cases, compared with 62% for the full method.
This raises the possibility that the search machinery adds complexity
without improving recovery in the principal benchmark.

What must be fixed: Expand the simulation design to cover a broader
and more systematic set of structural laws, including difficult cases
and misspecified grammars. Use multiple independent search seeds and
report the distribution of outcomes, not only one realization. Include
ablations that isolate the contribution of the symbolic search,
templates, weighting, and diagnostic. Explain the filtering from 1,715
draws to 12 retained laws and assess how that filtering affects external
validity.
M8. The comparison with modern conditional-moment and nonparametric IV methods is inadequate
The paper's benchmark discussion does not adequately engage with modern
methods designed to estimate or solve conditional moment restrictions
under endogeneity. Relevant approaches include adversarial or minimax
GMM, DeepGMM, variational moment methods, and modern nonparametric IV
estimators. A comparison with a limited set of conventional baselines is
not enough to establish the value added of Symbolic IV.

The extrapolation comparison with spline IV is also potentially unfair
if the spline benchmark is evaluated outside its effective support or
under a specification that is not tuned comparably. More generally, the
paper needs to clarify whether its contribution is improved
structural-form discovery, function estimation, extrapolation, or
interpretability. These are different objectives and require different
benchmarks.

What must be fixed: Add carefully tuned comparisons with relevant
conditional-moment and nonparametric IV estimators, including methods
such as AGMM, DeepGMM, VMM, Dual IV, DFIV, and Kernel IV where
applicable. Use comparable tuning and evaluation protocols. Report
performance separately for in-support function estimation,
extrapolation, structural-form recovery, and computational cost. Explain
why each benchmark is appropriate for the claim being evaluated.
M9. The ENIGH demand application is not presented as a coherent demand system
The empirical demand analysis estimates separate share equations without
imposing the adding-up restrictions that characterize a coherent demand
system. The application also does not adequately address survey weights,
demographic covariates, household heterogeneity, or the treatment of
zero expenditure shares. These omissions matter for the interpretation
of estimated Engel curves and for comparisons across expenditure
categories.

Without adding-up restrictions and a careful treatment of the survey
design, the separate equations need not be mutually consistent as a
system of household demands. The resulting symbolic expressions may be
interpretable individually while failing to describe a coherent
allocation of the household budget.

What must be fixed: Explain the target population and survey design,
use or justify not using survey weights, and incorporate relevant
demographic controls and household heterogeneity. Address zero shares
and corner solutions. Either impose the relevant demand-system
restrictions or explicitly limit the claims to separate reduced-form
share relationships rather than a coherent demand system.
M10. The paper conflates candidate coverage, functional-form recovery, and function identification
The method searches over a finite and data-dependent grammar. A selected
expression can therefore be the best available candidate without being
the true structural form. Conversely, a candidate can approximate the
true function well over the observed support while having a different
symbolic representation. These are distinct outcomes.

The reported concordance results do not adequately separate these
possibilities. The finding that many concordant runs do not contain the
true form among the candidates is particularly important: it shows that
concordance cannot be equated with recovery of the true structural
equation. More generally, the paper needs to distinguish identification
of a function from selection of one symbolic representation among
observationally or approximately equivalent expressions.

What must be fixed: Define the estimands and success criteria
separately. Report candidate coverage, exact symbolic recovery,
parameter recovery where meaningful, and function-distance performance
on both observed and broader domains. Discuss observational equivalence
and representation dependence. Avoid describing candidate selection or
concordance as structural discovery unless the relevant conditions are
established.
3. Minor concerns
1. Representation-dependent complexity. The node-count complexity
   measure can assign different penalties to algebraically equivalent
   or nearly equivalent expressions. The paper should discuss this
   dependence and report sensitivity to alternative complexity
   measures.
2. Bounds on constants. The rationale for the constant bounds used
   in the search should be explained, and the authors should report how
   often estimates hit those bounds.
3. First-stage statistics. First-stage (F)-statistics are useful
   relevance diagnostics but should not be presented as evidence for
   instrument validity. The paper should state this distinction
   consistently.
4. Diagnostic threshold. The choice (\tau=0.2{=tex}) requires
   stronger justification. Table 29 shows that false alarms vary from
   7% to 17%, while the share of statistical failures detected ranges
   from 24% to 48%. This sensitivity should be made more prominent.
5. Stochastic reproducibility. The paper should report software
   versions, search seeds, stopping rules, number of restarts, and
   computational budgets. The current stochastic search makes exact
   reproducibility and variability assessment essential.
6. Limited multivariate evidence. The simulation evidence includes
   only one two-regressor law. This is insufficient to support broad
   claims about discovery with multiple endogenous regressors.
7. Zero expenditure observations. The treatment of zero expenditure
   observations in the demand application should be made explicit,
   including whether they are excluded, transformed, or modeled as
   corner solutions.
8. Extrapolation metrics. Extrapolation results should be
   interpreted cautiously and accompanied by clear definitions of the
   evaluation domain and support boundaries.
9. Equivalent parameterizations. The authors should clarify how
   algebraically equivalent expressions, parameter rescalings, and
   redundant terms are handled in candidate comparison.
10. Computational costs. Report wall-clock time, hardware,
    parallelization, and computational scaling with sample size, number
    of instruments, and grammar size.
4. Missing or insufficiently engaged literature
The issue is not simply that every relevant paper must be cited. The
manuscript needs to explain how its objective and method differ from
existing work, and it needs to benchmark against the most relevant
alternatives.
Conditional-moment and adversarial/minimax IV methods
The paper should more fully engage with work on adversarial and minimax
estimation under conditional moment restrictions, including:
- Lewis and Syrgkanis (2018), on adversarial GMM.
- Bennett, Kallus, and Schnabel (2019), on DeepGMM.
- Dikkala et al. (2020), on minimax estimation of conditional moment
  models.
- Bennett and Kallus (2023), on variational moment methods.
Some of this literature may already appear in the references, but it is
not sufficiently integrated into the methodological comparison.
Modern nonparametric IV
The paper should discuss and, where feasible, compare against modern
nonparametric IV methods, including Dual IV, DFIV, Kernel IV, and
adaptive sieve approaches. The relevant comparison is not only
predictive accuracy: it should clarify when a symbolic representation
provides an advantage over flexible function estimation and what
inferential guarantees are sacrificed or gained.
Conditional-moment specification testing and identification
The paper should more clearly situate its diagnostic and identification
claims relative to the literature on conditional-moment testing and
specification, including:
- Newey (1985).
- Bierens (1990).
- Donald, Imbens, and Newey (2003).
- Tripathi and Kitamura (2003).
- Horowitz (2006).
The paper should explain how its concordance diagnostic differs from
specification tests and confidence procedures for conditional moment
models, and why its interpretation is warranted.
Demand systems and Engel curves
For the household demand application, the paper should engage more
directly with the literature on Engel curves, demand systems, and
nonparametric demand estimation, including:
- Banks, Blundell, and Lewbel (1997).
- Blundell, Chen, and Kristensen (2007).
- Deaton and Paxson (1998).
This literature is relevant to the interpretation of the applications,
particularly adding-up restrictions, household heterogeneity, corner
solutions, and survey design.
Post-selection inference and candidate-generation uncertainty
The paper should also discuss the inferential consequences of selecting
a symbolic expression from a data-dependent, stochastic
candidate-generation procedure. The uncertainty associated with
selecting among candidates is distinct from uncertainty conditional on a
fixed candidate class. The paper needs to address candidate coverage
failure and the extent to which its reported uncertainty accounts for
the search process itself.
5. Recommendation
Reject.

The paper addresses an interesting problem: producing interpretable
structural equations in settings with endogenous regressors. However,
the current manuscript does not establish that the implemented procedure
has the theoretical properties attributed to it, and its central
reliability diagnostic is not justified for the statistic actually used.
The empirical applications also rely on exclusion restrictions that are
not convincingly defended, while the simulation and benchmark evidence
is too limited to establish that the method reliably discovers
structural forms or improves on existing conditional-moment and
nonparametric IV approaches.

The key issue is not that the paper needs a larger collection of
robustness checks. The gap between the theory and the implemented
algorithm, together with the mismatch between the theoretical and
empirical diagnostic, affects the central claims of the paper.
Addressing these problems would require substantial methodological
development and a redesigned empirical evaluation.

Three changes would most improve the paper:
1. Develop theory for the actual algorithm, including the growing
   candidate class, stochastic search, data-dependent basis
   construction, estimated weighting matrix, and dependence
   structure---or substantially narrow the theoretical claims.
2. Provide a valid reliability diagnostic for the implemented
   procedure, or explicitly recast concordance as a heuristic and
   separate candidate coverage, true-form recovery, and function-level
   performance.
3. Strengthen the empirical case, with credible instrument
   arguments, broader simulations with repeated search seeds, modern IV
   benchmarks, and applications that address survey design,
   demand-system coherence, and clustering.
In its present form, the manuscript demonstrates that GMM criteria can
be used to rank symbolic candidates. It does not yet demonstrate that
the proposed implemented procedure is a theoretically justified and
empirically reliable method for discovering structural equations under
endogeneity.