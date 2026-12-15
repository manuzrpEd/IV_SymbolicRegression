# Literature for the new framing: a verified review (staging)

Purpose: related work for the paper as now framed. The outcome depends on d = 1, 2, 3 endogenous regressors
through an unknown f, with E[y - f(x) | z] = 0. The procedure P (Section "The procedure" of
`sections/library.tex`) has five steps:
1. a control-function spline first step;
2. a library of economic forms fitted to the first-step fit h-hat, keeping the 40 best by a least-squares BIC;
3. three PySR searches on (X, h-hat);
4. a GMM refit of every candidate, selecting by J_n(s) + p_s ln n + 0.5 l_s ln(9 + d);
5. a report with the guarded Anderson-Rubin screen and a verdict that can abstain.

Conventions. "in bib" means the key is in `paper/references.bib`. "new" means the entry is in
`paper/staging/references-new.bib`. Every new entry was checked on 2026-12-13 against a primary source:
- the DOI resolver (the doi.org CSL record) for authors, title, journal, volume, number, pages and year;
- the Econometric Society, Oxford Academic, Cambridge Core or SpringerLink page, a PMLR/NeurIPS proceedings
  page, arXiv, or the author's own page, for the fields the DOI record lacks. These are the end pages of
  JSTOR-registered articles, editors and series, and are named entry by entry below where they matter.

RePEc/IDEAS and search engines were used only to find papers and read abstracts, never as the source of a
field.

What the content notes rest on:
- For new references: the abstract or full text, read in this session. "Abstract checked" marks a point that
  carries weight.
- For entries already in the bib: their standard content and the current introduction's description. These
  were not all re-read; "(not re-read)" marks the cases where that matters.

Counts:
- New references verified and recommended: 55, plus 8 optional, all 63 in references-new.bib (the
  optional ones are grouped last in that file).
- Entries already in references.bib re-checked against a primary source in this session: 80. This led to
  the corrections in Section 8.
- Not verifiable, kept out of the .bib: 6 references (Section 10).

---

## 1. Strand (a): model and moment selection in GMM; non-nested comparison

**How P's rule relates to Andrews-Lu.** P refits every candidate with the same K instruments and the same
pilot weight. With a common moment vector, J_n + p ln n = [J_n - (K - p) ln n] + K ln n. That is Andrews
and Lu's MMSC-BIC plus a constant. So, apart from the complexity term, P's rule is MMSC-BIC applied to
*model* selection with fixed moments. Andrews and Lu state their results for the efficient-weight J; the
consistency argument needs only J_n = O_p(1) for a correctly specified model and J_n/n bounded away from
zero for a misspecified one, which holds for any weight with a positive definite limit.

### Already in references.bib
- `hansen1982`: GMM and the J statistic. A correctly specified finite-dimensional model is estimated at
  rate root-n whatever the number of regressors. This is the benchmark set against the NPIV rates of
  strand (b).
- `andrews1999`: moment selection criteria (J minus a term increasing in the number of moments, which
  rewards using more of them). They consistently select the largest set of valid moments. P fixes the moments and selects the model, which
  is the other half of the problem.
- `andrewslu2001`: model and moment selection criteria (MMSC; BIC, HQIC and AIC versions) and downward
  testing; consistent selection of the correct model and moments from a finite list. This is the formal
  precedent for P's rule (see the identity above). What P adds:
  - candidates are generated from the data (library and PySR on h-hat), not listed in advance;
  - the candidates are nonnested nonlinear forms;
  - there is an expression-complexity term.
- `hongprestonshum2003`: GEL versions of the MMSC, with an EL/ET statistic in place of J. The relation is
  the same; an EL version of P's rule would fall under their results.
- `chengliao2015`: an information-based LASSO that selects valid and relevant moments among many. It
  selects moments, not functional forms.
- `sinwhite1996`: information criteria for possibly misspecified likelihood models. Their consistency notion
  is selection of the model closest in KLIC, and of the most parsimonious among equally close ones. This is
  the relevant notion off the library, where every candidate is misspecified.
- `vuong1989`: a test of whether two nonnested, possibly misspecified models fit equally well. P ranks
  candidates; it does not test them.
- `riversvuong2002`: extends Vuong's test to general estimation criteria and dynamic models. Hall and
  Pelletier apply it to GMM minimands.
- `shi2015`: a modification of the Vuong test with uniformly controlled size, including the overlapping case
  where the classical statistic degenerates. This bears on overlapping library forms.
- `hallpelletier2011` (DOI wrong in bib; see Section 8): the limiting distribution of the Rivers-Vuong
  statistic for GMM minimands (abstract checked).
  - If both models are misspecified, the statistic is standard normal under equal fit, but "the ranking
    could be determined by the choice of the weighting matrix".
  - If both are correctly specified or locally misspecified, the null distribution is nonstandard.
  - This applies directly to P off the library: P ranks misspecified candidates by J under a pilot weight,
    so the ranking can depend on that weight.
- `amemiya1974`: NL2SLS, the estimator class of P's refit of nonlinear forms.
- `amemiyapowell1981`: Box-Cox ML compared with NL2SLS. It chooses a transformation within one family under
  endogeneity; P chooses across families.
- `chenchen2008`: extended BIC, with an extra penalty that grows with the number of candidate models. P's
  candidate set grows (5 x 7^d library forms plus the search output), whereas plain BIC is tuned for a small
  fixed set.
- Specification search and post-selection inference: `leamer1983`, `white2000`, `hooverperez1999`,
  `hendrykrolzig2005`, `hendrydoornik2014` (automatic general-to-specific selection), `potscher1991`,
  `leebpotscher2005`, `berk2013`, `fithiansuntaylor2014`, `andrewskitagawamccloskey2024`. They explain why
  P's Anderson-Rubin screen is not a confidence set after selection, and why the verdict may abstain.
  `hansenlundenason2011` (model confidence set) is the alternative of reporting the set of forms not
  rejected rather than one form.
- `hjortclaeskens2003`, `claeskenshjort2008`: the focused information criterion and model averaging;
  `ditraglia2016` (new) carries the focused idea to GMM.
- Penalized IV/GMM: `caner2009`, `belloni2012`, `gautierrose`, `fanliao2014`, `linfengli2015`. They select
  coefficients or instruments in models that are linear in a fixed dictionary; none selects among
  nonlinear functional forms.

### Missing, recommended (new)
- `hallinouejanashin2007`: the relevant moment selection criterion, based on the entropy of the limiting
  distribution of the GMM estimator. It picks the most informative valid moments. P keeps the instruments
  fixed; this criterion is the tool if the instrument basis is to be chosen.
- `ditraglia2016`: the focused moment selection criterion, which chooses moments to minimize the asymptotic
  MSE of a target parameter and admits slightly invalid moments. P's targets are f and its derivatives; a
  version of P's criterion focused on elasticities would be the analogue.
- `canerhanlee2018`: adaptive elastic-net GMM selecting nonzero coefficients and valid moments together
  ("simultaneous model and moment selection"). "Model" there means which coefficients of one parametric
  model are nonzero, not which functional form; worth one clause, because the title invites confusion.
- `liao2013`: GMM shrinkage that consistently selects the correct moments from a possibly misspecified set,
  with oracle efficiency, also when the sure moments identify weakly (abstract checked).
- `hallpeixe2003`: a consistent procedure for selecting relevant instruments, a complement to the above.
- `smith1992`: non-nested tests for two competing models, each estimated by GMM. They test pairs of models
  given in advance; P ranks many generated candidates.
- `ramalhosmith2002`: GEL versions of non-nested tests for moment-condition models.
- `chenhongshum2007`: nonparametric (empirical) likelihood ratio tests between a parametric likelihood model
  and a moment-condition model, the Vuong idea with EL.
- `marmerotsu2012`: Vuong/Rivers-Vuong-type comparison of misspecified moment restriction models under a
  measure of fit chosen by the researcher (a weighted norm of the moments), with power optimality. It is
  the test counterpart of ranking candidates by a J-type fit.
- `otsuwhang2011`: non-nested tests for competing *conditional* moment restriction models via conditional
  EL (abstract checked: moment-encompassing, Cox-type and efficient score-encompassing tests, built on the
  conditional EL of `kitamuratripathiahn2004`). P's model is a conditional moment restriction, but P uses a
  finite set of unconditional moments.
- `hongpreston2012`: abstract checked. "Under these conditions, Bayesian posterior odds and BIC consistently
  select among nested models, but not among nonnested or overlapping ones." This directly qualifies P's
  BIC-type rule among nonnested library forms (see the note below).
- `chibshinsimoni2018`: Bayesian exponentially tilted EL marginal likelihoods to compare moment-condition
  models, with consistent selection; the Bayesian counterpart of P's criterion.
- `godfrey1983`: non-nested tests after estimation by IV or least squares (linear models).
- `ericsson1983`: asymptotic properties of IV statistics for testing non-nested hypotheses (linear
  simultaneous equations). With `godfrey1983`, these are the first IV-specific non-nested tests; both
  compare two given linear models.
- `pesaransmith1994`: a generalized R^2 criterion for choosing among regression models estimated by IV. This
  is the oldest precedent for "choose the form by its fit under IV", for models specified in advance.
- `pollakwales1991`: the likelihood dominance criterion for choosing between nonnested models; a
  likelihood-based alternative to information criteria for choosing a specification, outside IV. The
  registered title is "The likelihood dominance criterion"; the subtitle "A new approach to model selection"
  appears only on RePEc, so the .bib uses the registered title.

### Optional (new, verified)
- `otsuseowhang2012`: non-nested conditional moment tests using unconditional EL, a simpler implementation of
  `otsuwhang2011`.
- `davidsonmackinnon1981`: the J and P non-nested tests for regressions, which `godfrey1983` extends to IV.
  Cite it if the text needs to separate Davidson and MacKinnon's "J test" from Hansen's J.
- `kim2002`: a limited-information likelihood derived from moment conditions (entropy/I-projection) and the
  Bayesian analysis based on it. It supports reading J/2 as the log-likelihood term of a BIC-type criterion
  (our reading, not a statement of the paper).
- `kitamuratripathiahn2004`: conditional EL for conditional moment restriction models; an alternative to
  P's finite set of unconditional moments.

**"Kitamura's non-nested GMM".** Kitamura's working papers on comparing misspecified or non-nested
moment models were not published; see Section 10. The published papers on that line that I could verify
are `chenhongshum2007`, `otsuwhang2011` (built on `kitamuratripathiahn2004`) and `ramalhosmith2002`.

**Note for the text (selection consistency).**
- Suppose exactly one candidate is correctly specified. Under a weight matrix that converges, its J_n is
  O_p(1), and J_n of a misspecified candidate grows like n. So J_n + p ln n selects it with probability
  tending to one (Andrews-Lu argument).
- Several candidates may be correctly specified, nested or overlapping (Cobb-Douglas inside CES):
  - if they differ in p, the ln n term picks the one with fewest constants;
  - if they have the same p, the J differences are O_p(1) and the complexity term 0.5 l ln(9 + d) is O(1),
    so the choice stays random in the limit. This is the case where `hongpreston2012` shows BIC-type rules
    fail.
- Off the library, every candidate is misspecified and `hallpelletier2011` shows the ranking can depend on
  the weight.
- The text should say which of these cases its consistency claim covers.

---

## 2. Strand (b): NPIV with several regressors; rates for the function and its derivatives

**The explicit statements on dimension**, all checked in this session:
- `chenchristensen2018`, read in arXiv:1508.03365v3 (Corollary 3.1, Theorem 3.2; check the theorem numbers
  against the published article before citing them):
  - X has compact support in R^d (Assumption 1(i));
  - in the mildly ill-posed case, sieve NPIV estimates h0 and its derivatives of order |alpha| at the sup-norm
    rate (n/log n)^{-(p - |alpha|)/(2(p + varsigma) + d)} (Corollary 3.1(2.a));
  - this is the minimax lower bound (Theorem 3.2);
  - in the severely ill-posed case the rate is (log n)^{-(p - |alpha|)/varsigma};
  - the introduction states that "any estimator of h0 in an ill-posed NPIV model must necessarily converge
    slower than their nonparametric LS counterpart";
  - with no ill-posedness (varsigma = 0), Corollary 3.1 gives Stone's optimal rates for derivatives.

  The rate therefore deteriorates with d, with the order of the derivative and with the degree of
  ill-posedness. A correctly specified parametric model estimated by GMM converges at root-n whatever d
  (`hansen1982`). This is the paper's central contrast.
- `chenreiss2011` (new): minimax lower bounds in mean integrated squared error for NPIV and indirect
  regression; the sieve minimum-distance estimator attains them, in the mildly and severely ill-posed cases
  (abstract checked).
- `stone1982` (new), abstract checked: for a p-times differentiable regression function of d variables, the
  optimal rate for its derivative of order m is n^{-r} in L^q, and (n^{-1} log n)^r in sup norm, where
  r = (p - m)/(2p + d). This is the benchmark without endogeneity; NPIV can only be slower.
- `stone1985` (new), abstract checked: additive models are estimated, for any number J of regressors, at
  the same optimal rate as for J = 1. Structure, not only parametric form, defeats the curse of
  dimensionality.
- `schmidthieber2020` (new), abstract checked: under a general composition assumption, which includes
  generalized additive models, sparse deep ReLU networks attain the minimax rates up to log factors. These
  rates are governed by the smoothness and number of arguments of the components, not by the ambient
  dimension.
  - Our reading: P's library forms are compositions of univariate blocks through one aggregator (sum,
    product, CES, min or max), so their effective dimension is low even before they are parametric.

### Already in references.bib
- `neweypowell2003`: identification of f through completeness, and consistency of a series NPIV estimator.
  Completeness is the condition under which E[y - f(x) | z] = 0 identifies f.
- `hallhorowitz2005`: kernel-based, Tikhonov-regularized NPIV with optimal L2 rates.
- `bck2007`: sieve minimum-distance NPIV for shape-invariant Engel curves, with rates.
- `darolles2011`: Tikhonov-regularized kernel NPIV, with rates.
- `chenpouzo2012`: penalized sieve minimum distance for conditional moment models with possibly nonsmooth
  residuals, with rates. It is the general theory behind penalized sieves; the paper's ridge-penalized
  sieve baseline is currently uncited, and this is the natural citation for it.
- `chen2007`, `carrascoflorensrenault2007`: handbook chapters on sieves and on regularization of linear
  inverse problems.
- `horowitz2011`, abstract checked: parametric forms make strong assumptions "rarely if ever justified by
  economic theory" and can mislead. This is the cost of assuming a form, which P's search aims to avoid.
- `chenchristensenkankanala2025`: data-driven choice of the sieve dimension, with uniform confidence bands
  for structural functions *and elasticities*. It is current best practice for NPIV elasticities and the
  natural reference for the derivative comparison.
- `breunigchen2024`: adaptive, rate-optimal tests in NPIV.
- `horowitz2006`: a test of a parametric model against a nonparametric alternative under IV, the classic way
  to check a chosen form. P's verdict plays a related role.
- `chenpouzo2015`: sieve Wald and QLR inference on functionals.
- `aichen2003`: efficient estimation with unknown functions.
- `neweypowellvella1999`: the control function, which is P's first step.
- `imbensnewey2009`, `blundellpowell2003`.

### Missing, recommended (new)
- `chenreiss2011`, `stone1982`, `stone1985`, `schmidthieber2020`, as above.
- `johannesvanbellegemvanhems2011`: rates for ill-posed problems with an estimated operator, including upper
  bounds for the *derivatives* of the structural function (abstract checked).
- `horowitz2014`: a review of ill-posedness, regularization and inference. Abstract checked: "a hypothesis
  test can be more precise in a certain sense than an estimator". This is relevant to P's use of a
  test-based verdict alongside the fitted formula.
- `chenchentamer2023`: neural-network sieves for weighted average derivatives in NPIV, with designs of up to
  13 continuous covariates. In their simulations tuning is more delicate with neural networks, and stable
  inference is harder to achieve than with splines. This holds even for an average derivative, which is
  root-n estimable; pointwise derivatives and elasticities, which P targets, are harder still (the rates
  above).

### Optional (new)
- `horowitz2014adaptive`: an empirical choice of the regularization parameter in NPIV, relevant to how the
  sieve baselines are tuned.
- `florensjohannesvanbellegem2012`: IV regression in partially linear models, a semiparametric reduction of
  dimension between NPIV and a parametric form.

**Note for the text.** P is not exempt from the curse: its first step is a nonparametric control-function
regression in d dimensions. The library and the searches escape it only when the true form is among the
candidates. This is the paper's off-library claim (P does not beat its own first step), and these
references support it.

---

## 3. Strand (c): shape restrictions and functional form

### Already in references.bib
- `chetverikovwilhelm2017`: monotonicity of the structural function and of the first stage makes
  constrained NPIV much more precise in finite samples. It is a restriction-based alternative to choosing a
  parametric form.
- `bhp2012`: NPIV gasoline demand under Slutsky restrictions.
- `freybergerhorowitz2015`: shape restrictions with discrete instruments (partial identification).
- `bck2007`: shape invariance.
- `deatonmuellbauer1980`: AIDS (not re-checked; see Section 10).
- `bankslewbel1997` (QUAIDS), `lewbelpendakur2009` (EASI), `blundellduncanpendakur1998`,
  `hausmanneweypowell1995`: demand and Engel-curve forms.
- `kronberger2022`: shape constraints inside symbolic regression, the symbolic-regression side of this
  strand.

### Missing, recommended (new)
- `compiani2022`, **the closest econometric precedent in spirit**. A nonparametric approach to demand for
  differentiated products. Abstract checked: "I also illustrate how the nonparametric approach may be used to
  guide the choice among parametric specifications." What it lacks, and P supplies: an automated library or
  search, and a formal selection rule.
- `bhp2017`: the Slutsky inequality imposed on a nonseparable demand function.
- `chernozhukovneweysantos2023`: inference under shape restrictions in conditional moment models, built on
  the GMM objective with and without the restrictions (abstract checked). It is the tool if P's refit
  imposes monotonicity or concavity on library forms.
- `matzkin1994`: Handbook of Econometrics vol. 4, eds. R. F. Engle and D. L. McFadden, ch. 42; the volume and
  editors come from Matzkin's own CV page. It explains how restrictions of economic theory (monotonicity,
  concavity, homogeneity) are used in nonparametric estimation. P uses economic structure through its
  library instead.
- `christensenjorgensonlau1973`: the translog, used as P's template and as a parametric baseline. The pages
  (28-45) are not in the DOI record and come from Lau's own CV.
- `diewert1971`: the generalized Leontief flexible form. It is not the fixed-proportions "Leontief
  technology in logs" of P's library (a min form); the text should keep the two apart.
- `boxcox1964`: power transformations, the classical one-parameter family for choosing functional form by
  likelihood. `amemiyapowell1981` (in bib) estimates it under endogeneity.
- Production functions, the canonical setting where functional form and endogeneity meet:
  - `marschakandrews1944`: inputs respond to productivity known to the firm, the original endogeneity
    problem;
  - `olleypakes1996` and `levinsohnpetrin2003`: investment and intermediate inputs as proxies for
    productivity;
  - `ackerbergcavesfrazer2015`: identification problems of those estimators and the ACF alternative;
  - `gandhinavarrorivers2020`: proxy and timing moments alone do not identify a gross-output production
    function; they use the first-order condition of a flexible input.

  These identify through timing and proxy restrictions, not external instruments. Applications usually
  fix Cobb-Douglas or translog beforehand. P is complementary: with external instruments it chooses the
  form. Only the metadata of these five was checked in this session; the content notes are the standard
  descriptions of these papers (not re-read).

### Not verified (Section 10)
Arrow, Chenery, Minhas and Solow (1961), the CES; Kmenta (1967); Cobb and Douglas (1928).

---

## 4. Strand (d): machine-learning IV

### Already in references.bib
- `hartford2017`: DeepIV, with a mixture-density first stage and an outcome network fitted by integrating
  over it.
- `singh2019`: kernel IV, a two-stage kernel ridge method. It is cited for the "kernel IV" baseline.
- `bennett2019`: DeepGMM, adversarial GMM with neural networks.
- `dikkala2020`: minimax (adversarial) estimation of conditional moment models over general function
  classes, with rates. The introduction cites it with `zhang2023` for the kernel minimax baseline.
- `lewissyrgkanis2018`: superseded by `dikkala2020`; see Section 8.
- `muandetmehrjou2020`: DualIV, a dual formulation that avoids estimating the first-stage conditional
  expectation.
- `liao2020`: adversarial neural estimation of structural equation models.
- `xu2021`: DFIV, learned features in both stages.
- `bennettkallus2023`: the variational method of moments.
- `zhang2023`: kernel maximum moment loss (MMR-IV). The "RKHS minimax" baseline of `library.tex` cites it.
- `chernozhukov2018`: DML.

**Relation.** All of these return a flexible estimate, with rates that depend on the complexity of the
function class and therefore on d, and none returns a closed form. P could use any of them as its first
step; it uses a control-function spline.

### Missing, recommended (new)
- `chenchentamer2023`, as in strand (b): neural-network NPIV for average derivatives, and the difficulties
  in several dimensions.

---

## 5. Strand (e): symbolic regression and interpretable models

### Already in references.bib
- `schmidt2009`: genetic-programming search that recovers conservation laws from experimental data.
- `udrescu2020`: AI Feynman, recursive symbolic regression using physics-inspired properties.
- `cranmer2023`: PySR, the search engine of P.
- `lacava2021`: SRBench (published version: Section 8).
- `cranmer2020`: fits a network with inductive biases, then distils it into formulas by symbolic regression.
  Steps 2-3 of P are this route applied to the control-function fit h-hat.
- `guimera2020`: the Bayesian machine scientist, which ranks expressions by a BIC-based marginal likelihood
  combined with a prior on expression structure. It is a precedent for P's "BIC plus complexity" criterion
  (not re-read).
- `bartlett2024`: exhaustive symbolic regression, which enumerates expressions up to a given complexity and
  ranks them by description length. It is the enumerative analogue of P's library with a complexity term
  (not re-read).
- `fajardofontiveros2023`: closed-form models are learnable only below a noise threshold. Beyond it no
  method recovers the true model, which is one reason a verdict should be able to abstain (not re-read).
- `petersen2021`, `biggio2021`, `kamienny2022`: other search engines (reinforcement learning, pretrained
  transformers) that P's step 3 could use.
- `virgolinpissis2022`: symbolic regression is NP-hard, so no search is guaranteed to find the true form.
  This motivates the library as a complement to search.
- `kronberger2022`: shape-constrained symbolic regression.
- `cornelio2023` (AI-Descartes), `corywright2024` (AI Hilbert): background theory in discovery. P's
  library is the econometric version of background knowledge.
- `russeil2024`: multi-view symbolic regression.
- `brunton2016`: SINDy, sparse regression over a fixed library of terms that enter linearly. It is the
  library-plus-selection logic of equation discovery, without endogeneity.
- `campsvalls2023`: a review of causal and equation discovery.
- `balla2025`, `rossetti2026`: applications to social-science and economic data. Neither uses instruments,
  as the current introduction describes them (not re-read).

### Missing, recommended (new)
- `koza1992`: the genetic-programming book behind GP-based symbolic regression (MIT Press, 1992; checked on
  the author's own site).
- `koza1991`: "A genetic approach to econometric modeling", in Bourgine and Walliser (eds.), *Economics and
  Cognitive Science*, Pergamon, 1991, pp. 57-75, checked on the author's own site. According to the
  author's publication list it rediscovers the exchange equation from macroeconomic data. It is the earliest
  symbolic regression in economics that I found. The chapter itself was not read.
- `duffyenglewarnick2002`: symbolic regression to infer strategies from experimental data (SpringerLink
  chapter page: editor Shu-Heng Chen, Studies in Fuzziness and Soft Computing vol. 100, Physica).
- `kronberger2011`: genetic-programming symbolic regression on US macroeconomic series, assembled into
  interaction networks (SpringerLink page: LNCS 6625).
- `verstyukdouglas2022`: fits graph neural networks to bilateral trade, then turns them into formulas by
  symbolic regression; the formulas contain terms resembling market-access functions (abstract checked). It
  is the closest economics example of the distillation route, with no treatment of endogeneity. A Crossref
  search found no published version, so it is cited as SSRN.
- `makkechawla2024`: a review of symbolic regression for scientific discovery.
- `rudin2019`: the case for interpretable models over post-hoc explanation in high-stakes settings, which
  motivates returning a formula.

### Optional (new)
- `kellerresselnikulski2026`: symbolic regression for implied-volatility parametrizations, compared with the
  established SVI form.
- `moralessheppard2026`: neuro-symbolic regression for nitrogen-response curves, compared with predefined
  parametric forms.

Both compare searched formulas with an established parametric form, as P compares searched candidates with
library forms; neither treats endogeneity.

---

## 6. Strand (f): the closest work

**Search** (2026-12-13):
- arXiv API, full-abstract queries: `abs:"symbolic regression"` combined with `instrumental`, `endogeneity`,
  `endogenous`, `confounding`, `confounders`, `causal`, `economics`, `economic AND cat:econ*`; also
  `cat:econ.EM`, `cat:econ.GN`, `cat:q-fin*`, and `"equation discovery"` with `instrumental`.
- About 25 web-search phrasings, including:
  - "symbolic regression" with "two-stage least squares" / "generalized method of moments" / "instrumental
    variable";
  - "symbolic regression" with "moment conditions" / "Euler equation";
  - equation discovery with hidden confounders and instruments;
  - SINDy with instrumental variables;
  - genetic programming with instrumental variables, and with GMM fitness;
  - automated selection of functional form (Cobb-Douglas, CES, translog) under IV and GMM;
  - symbolic distillation of an IV estimate;
  - KANs with instrumental variables;
  - large-language-model equation discovery with instruments.
- The list of papers using PySR in the PySR repository.

Not searched: Google Scholar, and SSRN or RePEc full text, which are not reachable by script. An
unindexed working paper cannot be ruled out; a Scholar query for "symbolic regression" "instrumental
variables" before submission is advisable.

**Result.** I found no paper or preprint that both:
1. generates candidate formulas from data, by symbolic regression or a library search; and
2. refits and selects them under external-instrument (conditional) moment restrictions.

The only hit combining PySR and instruments was this project's own repository. The nearest work, closest
first, with the precise difference:

1. `compiani2022` (econometrics). Nonparametric demand estimates are used to guide the choice among
   parametric specifications. *Difference:* the choice is informal; there is no automated library or search
   and no selection rule with stated properties. P automates that step and adds GMM selection and a verdict.
2. `cranmer2020`, `verstyukdouglas2022` (distillation). A flexible model is fitted, then formulas are
   searched on its fit. *Difference:* no endogeneity. The flexible fit is a prediction model, and the
   formulas are not refitted or selected under moment conditions. P's steps 2-3 are distillation of a
   control-function fit; its contribution is the refit and selection under E[u | Z] = 0 that follow.
3. `yan_srit`, causally constrained symbolic regression (SRIT). Genetic-programming candidates are filtered
   by residual-independence tests under structural-causal-model assumptions (abstract checked on SSRN; the
   full text could not be opened). *Difference:* no external instruments; the residual-independence logic
   presumes regressors unconfounded with the error, the case P is built to drop. The current introduction says
   this paper leaves the external-instrument case open; re-check that sentence against the full text before
   submission.
4. `guimera2026` (new; arXiv 2611.12458, 9 Nov 2026). Bayesian symbolic regression used for causal
   discovery, with parents and mechanisms read from the posterior over expressions. *Difference:* the
   target is the causal graph among observed variables; no instruments, and no treatment of unobserved
   confounding of a structural function.
5. `kacprzyk2024`. Discovers closed-form ODEs for longitudinal heterogeneous treatment effects.
   *Difference:* identification rests on the usual no-unmeasured-confounding assumptions of treatment-effect
   estimation; no instruments.
6. `li2026` (not re-read). Causally guided symbolic regression in hydrology. *Difference:* causal discovery
   guides the choice of inputs; no instruments.
7. `kuanglin2026`, `zeiringer2026`. Instrumental variables in nonlinear system identification; Kuang and
   Lin synthesize the instruments from the data. *Difference:* the IV corrects bias from noisy data in a
   model linear in its parameters over a fixed set of terms; there is no search or selection over
   nonlinear functional forms.
8. `pfisterbauerpeters2019` (CausalKinetiX), `petersbuhlmannmeinshausen2016`, `rothenhausler2021`.
   CausalKinetiX selects among a library of kinetic models by stability across experimental environments.
   Invariant causal prediction and anchor regression use exogenous environments or anchors, which are close
   to instruments; anchor regression interpolates between OLS and 2SLS. *Difference:* the selection
   criterion is invariance across environments, not GMM fit to instruments. CausalKinetiX's library is of
   ODE models, and anchor regression is linear and aimed at prediction.
9. Classical IV/GMM selection and non-nested testing among forms given in advance: `pesaransmith1994`
   (generalized R^2 under IV), `godfrey1983`, `ericsson1983`, `smith1992`, `andrewslu2001`,
   `hongprestonshum2003`, `hallpelletier2011`, `riversvuong2002`, `marmerotsu2012`, `otsuwhang2011`,
   `chibshinsimoni2018`; within one family, `amemiyapowell1981` (Box-Cox under NL2SLS).
   *Difference:* a small candidate set specified by the researcher; no candidate generation, no
   nonparametric first step, no verdict that abstains.
10. Specification tests of a given parametric form under IV: `horowitz2006`, and under conditional moments
    `bierens1990`, `tripathikitamura2003`, `donaldimbensnewey2003`. *Difference:* they test one form and
    do not propose forms. P's verdict could cite them as the testing side.
11. Sparse selection over a fixed dictionary, with or without IV: `brunton2016`, `belloni2012`,
    `caner2009`. *Difference:* models linear in the parameters. P's forms (CES, saturation, power, min/max)
    are nonlinear in their constants and are fitted by nonlinear GMM.

Screened and judged not close (not cited, not in the .bib):
- arXiv 2512.03607, "DeepRule": "endogenous" there refers to objectives in a game.
- arXiv 2506.12765, "Model risk in machine-learning distributional IV estimation" (C. Shaw): KANs and
  random forests as nuisance learners in DML for a distributional LATE; no formula search for a structural
  function.

**What the paper can claim.**
- The *combination* appears new: a formula search (library and symbolic regression) on a nonparametric IV
  first step, then GMM refit and selection, then a report that can abstain.
- Each component has precedents, and the text should not claim them: GMM model selection
  (`andrewslu2001`), non-nested comparison under IV, distillation (`cranmer2020`), nonparametric estimates
  guiding the choice of form (`compiani2022`), and BIC-plus-complexity ranking of expressions
  (`guimera2020`, `bartlett2024`).

---

## 7. Strand (g): weak instruments, for the planned extension

### Already in references.bib
- Linear IV:
  - `staigerstock1997` and `stockwrightyogo2002`;
  - `andrewsstocksun2019`, a review of weak instruments;
  - `montieloleapflueger2013`, the effective F;
  - `kleibergen2002` and `moreira2003`, robust tests;
  - `dufour1997`: bounded confidence sets are invalid under weak identification, so AR-type sets are needed;
  - `guggenbergerkleibergenmavroeidis2019` and `guggenberger2012`, subvector AR tests;
  - `mikushevasun2022`, many weak instruments.
- Nonlinear GMM:
  - `stockwright2000`, S-sets;
  - `kleibergen2005`, the GMM K test;
  - `andrewscheng2012`, weak, semi-strong and strong identification;
  - `chaudhurizivot2011`;
  - `andrews2018`, two-step robust confidence sets.
- NPIV identification: `canaysantosshaikh2013` (identification is not testable: power at most size),
  `dhaultfoeuille2011` (completeness), `santos2012` (partial identification).

### Missing, recommended (new)
- `stockyogo2005`: weak-instrument tests and critical values for linear IV (chapter page on Cambridge Core).
- `leemccrarymoreiraporter2022`: the tF adjustment for t-ratio inference in the single-IV model (abstract
  checked).
- `wright2003`: a test for lack of identification in GMM, a nonlinear analogue of first-stage diagnostics.
- `inouerossi2011`: testing for weak identification in possibly nonlinear models.
- `antoinerenault2009`: nearly-weak identification, with rates slower than root-n.
- `andrewscheng2014`: GMM estimators, tests and confidence sets when some parameters are unidentified or
  weakly identified in part of the parameter space; applied to nonlinear regression with endogeneity
  (abstract checked).
- `cheng2015`: robust inference in nonlinear models with mixed identification strength.
- `hanmccloskey2019`: identification failure caused by a Jacobian of deficient rank in parts of the
  parameter space, with a reparameterization and uniformly valid tests (abstract checked).
- `andrewsmikusheva2016`: conditional inference with a functional nuisance parameter, robust to weak
  identification in nonlinear GMM.
- `han2020`: weak instruments in a nonparametric triangular model. Weakness appears as concurvity, and a
  penalized series estimator is proposed (abstract checked). This bears directly on P's control-function
  first step.
- `junpinkse2012`: an Anderson-Rubin-type test for conditional moment restriction models with
  nonparametrically estimated instruments, size-correct whatever the identification strength (abstract
  checked). It is the closest analogue to P's guarded AR screen.
- `freyberger2017`: links the testability of completeness to consistency of NPIV estimators, a constructive
  answer to `canaysantosshaikh2013`.

**Note for the extension.** Library blocks have the form a * g(x; b): power, saturation a(1 - exp(-bx)),
exponential. When a is near zero, b is weakly identified even with strong instruments. That is exactly the
beta * h(x, pi) structure of `andrewscheng2012`, `andrewscheng2014` and `cheng2015`, so weak identification
in P can come from the form as well as from the instruments.

---

## 8. Corrections to entries already in references.bib

Do not edit references.bib from this file; these are for the author to apply.

1. **`hallpelletier2011`: wrong DOI.** `10.1017/S0266466610000356` resolves to Florens and Linton,
   "Introduction to the special issue on inverse problems". The correct DOI is
   `10.1017/S0266466610000344` (Hall and Pelletier, Econometric Theory 27(2):443-456, online 2010, print
   2011). Replacement:
   ```bibtex
   @article{hallpelletier2011,
     author = {Hall, Alastair R. and Pelletier, Denis},
     title = {Nonnested testing in models estimated via generalized method of moments},
     journal = {Econometric Theory},
     volume = {27}, number = {2}, pages = {443--456}, year = {2011},
     url = {https://doi.org/10.1017/S0266466610000344}
   }
   ```
2. **`lewissyrgkanis2018` is a preliminary version of `dikkala2020`.** The NeurIPS 2020 paper says, in a
   footnote: "A very preliminary version of this work appeared as Adversarial Generalized Method of Moments
   (see https://arxiv.org/abs/1803.07164)". Cite `dikkala2020` alone, or describe the 2018 arXiv paper as
   its preliminary version.
3. **`lacava2021` was published** in the NeurIPS Datasets and Benchmarks track (proceedings page checked):
   ```bibtex
   @inproceedings{lacava2021,
     author = {La Cava, William and Orzechowski, Patryk and Burlacu, Bogdan and de Fran{\c c}a, Fabr{\'\i}cio Olivetti and Virgolin, Marco and Jin, Ying and Kommenda, Michael and Moore, Jason H.},
     title = {Contemporary symbolic regression methods and their relative performance},
     booktitle = {Proceedings of the Neural Information Processing Systems Track on Datasets and Benchmarks 1 (NeurIPS Datasets and Benchmarks 2021)},
     editor = {Vanschoren, J. and Yeung, S.},
     year = {2021},
     url = {https://datasets-benchmarks-proceedings.neurips.cc/paper_files/paper/2021/hash/c0c7c76d30bd3dcaefc96f40275bdc0a-Abstract-round1.html}
   }
   ```
4. **`kuanglin2026` is a conference paper**: L4DC 2026 (Los Angeles, 17-19 June 2026), PMLR 331, pages
   1713-1740 (PMLR page checked). The bib has it as an article with an arXiv URL.
   ```bibtex
   @inproceedings{kuanglin2026,
     author = {Kuang, Simon and Lin, Xinfan},
     title = {Instrumental variables system identification with {$L^p$} consistency},
     booktitle = {Proceedings of the 8th Annual Learning for Dynamics and Control Conference},
     series = {Proceedings of Machine Learning Research}, volume = {331},
     pages = {1713--1740}, year = {2026},
     url = {https://proceedings.mlr.press/v331/kuang26a.html}
   }
   ```
5. **Missing DOIs** (all resolve to the entry as written):
   - `darolles2011`: 10.3982/ECTA6539
   - `chenchristensen2018`: 10.3982/QE722
   - `amemiya1974`: 10.1016/0304-4076(74)90033-5
   - `amemiyapowell1981`: 10.1016/0304-4076(81)90007-5
   - `chenchen2008`: 10.1093/biomet/asn034
   - `carrascoflorensrenault2007`: 10.1016/S1573-4412(07)06077-1
   - `lewbelpendakur2009`: 10.1257/aer.99.3.827
   - `guimera2020`: 10.1126/sciadv.aav6971
   - `bartlett2024`: 10.1109/TEVC.2023.3280250
   - `kronberger2022`: 10.1162/evco_a_00294 (the bib's URL is the arXiv preprint)
   - `yan_srit`: 10.2139/ssrn.6879831 (the registered DOI of the SSRN paper)
6. **Missing fields:**
   - `chen2007`: pages 5549--5632.
   - `udrescu2020`: article number eaay2631 (pages = {eaay2631}).
   - `balla2025`: article number 114.
   - `hartford2017`: PMLR volume 70, pages 1414--1423.
   - `campsvalls2023` lists "Camps-Valls, Gustau and others". The registered authors are Camps-Valls,
     Gustau and Gerhardus, Andreas and Ninad, Urmi and Varando, Gherardo and Martius, Georg and
     Balaguer-Ballester, Emili and Vinuesa, Ricardo and Diaz, Emiliano and Zanna, Laure and Runge, Jakob.
7. **NeurIPS and ICLR entries** that point to arXiv could point to the proceedings pages checked in this
   session:
   - `singh2019`: https://proceedings.neurips.cc/paper/2019/hash/17b3c7061788dbe82de5abe9f6fe22b3-Abstract.html
   - `bennett2019`: NeurIPS 32, pp. 3564-3574 (from the arXiv journal reference)
   - `dikkala2020`: https://proceedings.neurips.cc/paper/2020/hash/8fcd9e5482a62a5fa130468f4cf641ef-Abstract.html
   - `muandetmehrjou2020`: https://proceedings.neurips.cc/paper/2020/file/1c383cd30b7c298ab50293adfecb7b18-Paper.pdf
   - `liao2020`: https://papers.nips.cc/paper/2020/file/65a99bb7a3115fdede20da98b08a370f-Paper.pdf
   - `cranmer2020`: https://proceedings.neurips.cc/paper/2020/hash/c9f2f917078bd2db12f23c3b413d9cba-Abstract.html
   - `xu2021`: OpenReview sy4Kg_ZQmS7 (ICLR 2021)

---

## 9. Entries of references.bib re-checked in this session (80)

Checked against doi.org, publisher, society or proceedings pages, or arXiv. Fields matched unless listed in
Section 8.

`andrews1999`, `andrewslu2001`, `hongprestonshum2003`, `chengliao2015`, `sinwhite1996`, `vuong1989`,
`riversvuong2002`, `shi2015`, `caner2009`, `amemiya1974`, `amemiyapowell1981`, `hansen1982`, `chenchen2008`,
`neweypowell2003`, `hallhorowitz2005`, `bck2007`, `horowitz2011`, `darolles2011`, `chenpouzo2012`,
`chenchristensen2018`, `chenchristensenkankanala2025`, `carrascoflorensrenault2007`, `chen2007`, `aichen2003`,
`neweypowellvella1999`, `chenpouzo2015`, `horowitz2006`, `breunigchen2024`, `chetverikovwilhelm2017`, `bhp2012`,
`freybergerhorowitz2015`, `bankslewbel1997`, `lewbelpendakur2009`, `bennettkallus2023`, `zhang2023`,
`schmidt2009`, `udrescu2020`, `guimera2020`, `bartlett2024`, `fajardofontiveros2023`, `kronberger2022`,
`cornelio2023`, `corywright2024`, `balla2025`, `brunton2016`, `campsvalls2023`, `yan_srit`, `li2026`
(metadata only), `zeiringer2026`, `petersbuhlmannmeinshausen2016`, `pfisterbauerpeters2019`,
`rothenhausler2021`, `staigerstock1997`, `stockwrightyogo2002`, `andrewsstocksun2019`, `stockwright2000`,
`andrewscheng2012`, `kleibergen2005`, `montieloleapflueger2013`, `mikushevasun2022`, `dufour1997`,
`canaysantosshaikh2013`, `hendrydoornik2014`, `claeskenshjort2008`, `roystonaltman1994`, `hallpelletier2011`
(after the DOI correction), `hartford2017`, `singh2019`, `bennett2019`, `dikkala2020`, `muandetmehrjou2020`,
`liao2020`, `xu2021`, `cranmer2020`, `lewissyrgkanis2018`, `cranmer2023`, `rossetti2026`, `kacprzyk2024`,
`kuanglin2026`, `lacava2021`.

---

## 10. Not verified (not in references-new.bib)

- **Arrow, Chenery, Minhas and Solow (1961)**, "Capital-labor substitution and economic efficiency",
  Review of Economics and Statistics 43(3), DOI 10.2307/1927286.
  - Verified through doi.org: authors, title, journal, volume, issue, year and first page 225.
  - Not verified: the end page (250). The registry gives only the first page, and JSTOR and MIT Press Direct
    refuse automated access. A search snippet says Solow's own 1961 citation gives "pp. 225-50", but that
    is not a primary source for the article.
  - To add it: open the JSTOR page in a browser and confirm 225-250.
- **Kmenta (1967)**, "On estimation of the CES production function", International Economic Review 8(2),
  DOI 10.2307/2525600. First page 180 verified; end page (189) not verified, for the same reason.
- **Cobb and Douglas (1928)**, "A theory of production", American Economic Review 18(1, Supplement). No DOI,
  and the JSTOR page is blocked, so nothing beyond the citation could be checked.
- **Kitamura's non-nested comparisons**: "Comparing misspecified dynamic econometric models using
  nonparametric likelihood" (working paper, about 2000), and "A likelihood-based approach to the analysis of
  a class of nested and non-nested models" (working paper, about 2003). Neither was published, and no
  primary source (author page or repository) was found. Use `chenhongshum2007` and `otsuwhang2011` instead.
- **Hansen (2005)**, "Challenges for econometric model selection", Econometric Theory 21(1), DOI
  10.1017/S0266466605050048. The pages are not in the registry record and were not confirmed.
- **`deatonmuellbauer1980`** (already in bib): not re-checked; no DOI, JSTOR only.

Also seen but not recommended: MacKinnon, White and Davidson (1983), Journal of Econometrics 21(1):53-70,
DOI 10.1016/0304-4076(83)90119-7. Its metadata was verified, but I could not read its content (tests between
linear and log-linear models), so it is not used.

---

## 11. Suggested positioning (for the introduction)

Five sentences, keys in place of citations:

1. Nonparametric IV estimators of a structural function converge at rates that worsen with the number of
   endogenous regressors and with the order of the derivative, and no estimator can do better under the
   usual smoothness and ill-posedness conditions (`chenreiss2011`, `chenchristensen2018`; `stone1982`
   without endogeneity), whereas a correctly specified parametric form estimated by GMM converges at root-n
   whatever the dimension (`hansen1982`).
2. We exploit this gap by searching for the form instead of assuming it. Candidates from a library of
   economic forms (Cobb-Douglas, CES, Leontief) and from symbolic regression (`cranmer2023`) are fitted to a
   control-function first step (`neweypowellvella1999`), then refitted and ranked by GMM with a criterion
   that reduces to Andrews and Lu's MMSC-BIC plus a complexity term (`andrewslu2001`,
   `hongprestonshum2003`).
3. Model selection and non-nested testing among GMM and IV models take the candidate set as given
   (`andrews1999`, `hallinouejanashin2007`, `ditraglia2016`, `godfrey1983`, `smith1992`,
   `pesaransmith1994`, `hallpelletier2011`, `marmerotsu2012`, `otsuwhang2011`). Nonparametric estimates have
   guided the choice among parametric specifications only informally (`compiani2022`; `horowitz2011` on the
   cost of a wrong form).
4. Symbolic regression and equation discovery have been combined in three other ways, none of which refits
   and selects formulas under external-instrument moment conditions:
   - with causal constraints but without instruments (`yan_srit`, `guimera2026`, `kacprzyk2024`,
     `pfisterbauerpeters2019`);
   - with instruments, but only over fixed libraries linear in their parameters (`kuanglin2026`,
     `zeiringer2026`);
   - with the distillation of flexible fits (`cranmer2020`, `verstyukdouglas2022`).
5. To our knowledge the combination is new: a formula search on a nonparametric IV first step, GMM
   selection, and a verdict that can abstain. Each component has precedents, and BIC-type selection is
   consistent only when a single candidate fits best in the limit (`hongpreston2012`, `hallpelletier2011`).

If the body of the text wants the point that structure rather than parametric form defeats the curse of
dimensionality, cite `stone1985` and `schmidthieber2020` there (strand b).
