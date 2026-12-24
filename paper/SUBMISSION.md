# Posting the working paper: SSRN, MPRA and Zenodo

What to do, in order, with the text to paste. The working paper is two files, the paper (`main.pdf`, 46 pages) and
a supplement (`supplement.pdf`, 29 pages, numbered with an S), which refer to each other by section, table and
result number. The record of the earlier evaluations (`record.pdf`, 72 pages, and `record-supplement.pdf`, 176 pages:
the working paper of 19 December 2026 with a new title page) is built with them; the paper refers to it as part of the
replication package in the repository. Read `main.pdf` first: at least the abstract, the statements of the results
(Section 2.4), the tables of expectations (Tables 1, 5 and 9) and the application of Section 7. Then tag the release and post. Everything below is done
by you in a browser; nothing is automated. Sections 2 to 4 describe a first posting; the first version was
posted on 11 October 2026 (Section 5), so for the revised paper follow Section 6.

## 0. Before posting

1. Build the PDFs: `& paper\build.cmd` from PowerShell (or `bash paper/build.sh`). The outputs are
   `paper/main.pdf` and `paper/supplement.pdf`, and the record, `paper/record.pdf` and `paper/record-supplement.pdf`;
   check that the modification time of each has changed.
2. Commit everything and tag the release, for example:
   `git add -A && git commit -m "Working paper v0.1" && git tag -a v0.1 -m "Working paper, preliminary draft"`.
3. If you register an ORCID iD (free, https://orcid.org), add it to your SSRN, MPRA and Zenodo profiles and
   to the title page (`main.tex`, the `\thanks` footnote) before building. It keeps "Manuel Sanchez" and
   "Manuel Antonio Sanchez Garcia" attached to one record.

## 1. Metadata to paste (identical on every platform)

**Title.** Symbolic IV: Selecting Economic Functional Forms under Endogeneity

**Earlier titles.** The first version, 11 October 2026, posted on SSRN and archived on Zenodo: Symbolic IV: Discovering Structural Equations under Endogeneity. Drafts of 6 to 19 December 2026, in the repository only: Symbolic IV: Selecting Formulas for Structural Functions under Endogeneity

**Supplement.** Supplement to "Symbolic IV: Selecting Economic Functional Forms under Endogeneity"
(`supplement.pdf`): the laws of the evaluation, the draws of their generator by outcome, how the comparisons are
tuned, the results for each law, five tables made after the results had been read and development results on the
same samples; the earlier application in more detail, with the textbook forms, the half samples, the effect of household
size, the survey weights and a check of the control-function condition; where each number of the paper's summary of
the earlier evaluations is printed; the check of the condition on simulated samples; the laws and fuller tables of the second evaluation; and the other units of the application to Engel curves. The paper cites it by
section and table number, so the two files belong together; how each platform takes a second file is noted in
Section 6.

**Author.** Manuel Sanchez, Independent researcher, manuzrp@gmail.com

**Abstract** (the abstract of `main.pdf`, verbatim, in plain text for pasting):

Applied work takes elasticities from functional forms chosen in advance, and under endogeneity the form cannot be chosen by fit. We propose a procedure that chooses it under a control-function condition. Candidate formulas from a library of economic forms, textbook templates and symbolic-regression searches are estimated by least squares beside a spline in the first-stage residuals and compared by BIC. Two tests then decide whether the selected formula is reported or a nonparametric estimate in its place: one against the control-function spline, and one of the instruments' moment conditions with the estimation of the first stage taken into account. If a true form is in a fixed list of candidates and the control function is correctly specified, the selection is consistent and its elasticities converge at the parametric rate for any number of regressors; a version that splits the sample keeps the list fixed when candidates come from a search. Two evaluations were specified in public before their samples were drawn. In the first, on 54 new laws with one to three regressors, all ten expectations were met: where the condition holds, 87% of the reported formulas are within 0.2 standard deviations of the law, the errors of the elasticities are a half to a third of those of the spline, and bootstrap intervals that repeat the selection cover in 92% and 85% of cases for listed and unlisted laws. In the second, on 72 further laws and harder designs, seven of fourteen expectations were met. Its base design reproduces the first. With more noise or a weak first stage the gain over the spline remains for unlisted laws and shrinks or disappears for listed ones, 68% and 42% of the reported formulas are within 0.2, formulas are reported more often than expected for laws near or outside the class, and the intervals cover in 82% and 76% of cases over the three designs. A check of the condition, added after the first evaluation, rejects in 4 to 11% of the samples where it holds and in 93% under a strongly heteroskedastic first stage. The split version covers in 90% and 86% of cases against 88% and 83%, with a less accurate formula. In an application specified in advance, food Engel curves on three household samples, six of seven expectations were met: a formula with two constants is reported on each, with an interval for the expenditure elasticity about half as long as the spline's; but half samples do not reproduce its form, and on the two British samples the Working–Leser form passes the same tests. In Mexican data examined after the fact, a formula is reported for one budget share of eight.

**Keywords.** functional form; control function; symbolic regression; instrumental variables; model
selection; elasticities; Engel curves

**JEL codes.** C14 (semiparametric and nonparametric methods), C26 (instrumental variables), C52 (model
evaluation, validation and selection)

**Date.** This version 21 December 2026, the date on the title page of `main.pdf` (the title page of the supplement
says the same date); first version 11 October 2026. **Status.** Working paper, preliminary draft.

**Code and data statement.** Code, run records and replication guide at
https://github.com/manuzrpEd/IV_SymbolicRegression (make the repository public at the same time as the
first preprint, or give the Zenodo DOI instead). Data: public extracts, see REPLICATION.md section 2.

## 2. SSRN (author ID 7169072)

1. Log in at https://hq.ssrn.com, "Submit a paper" ("Submissions" → "Start new submission").
2. Upload `paper/main.pdf`. Title, abstract, keywords, JEL codes as above. Date: the date on the title page.
3. Authors: you are already the submitting author; affiliation "Independent" (SSRN lets you type a free
   affiliation if "Independent researcher" is not in its list).
4. Classification: Econometrics (eJournals: *Econometrics: Econometric & Statistical Methods*,
   *Econometric Modeling: Microeconometric Studies*), and Computer Science / Artificial Intelligence if
   offered. Choose "Working paper" as the paper type and leave "forthcoming/published" blank.
5. Rights: choose the open-access option if offered; otherwise SSRN's default posting licence is fine
   (it is non-exclusive and does not conflict with CC BY on the PDF itself).
6. Submit. SSRN screens new papers within a few days and then assigns the DOI (`10.2139/ssrn.XXXXXXX`).
   Record it: it goes into `CITATION.cff`, the Zenodo record and the next version of the title page.
7. Revisions: "Modify" on the paper's page uploads a new version; earlier versions stay in the record.

## 3. MPRA (user 116109, username manuzrp)

1. Log in at https://mpra.ub.uni-muenchen.de, "Manage deposits" → "New item".
2. Item type: MPRA Paper. Upload `paper/main.pdf` (PDF only).
3. Details: title and abstract as above; **Creators: family name "Sanchez", given name "Manuel"** (the item's
   author field is separate from your profile name, so the paper is attributed as "Sanchez, Manuel"); email
   as you prefer (the profile hides it); Institution: Independent researcher; Language: English;
   Keywords and JEL codes as above (MPRA requires at least one JEL code); Date: 11 October 2026,
   date type "Completion".
4. Deposit. MPRA checks that the paper is an economics working paper and that you are the author, usually
   within one to three working days, then publishes it with a stable URL
   (`https://mpra.ub.uni-muenchen.de/<id>/`) and indexes it in RePEc/IDEAS, which is how economists find it.
5. Revisions: a new version is deposited as a new item linked to the old one ("New version of").

## 4. Zenodo (logged in with GitHub)

Two ways. Both give a DOI and a timestamp; the second needs the repository to be public.

**A. Manual upload (works while the repository is private; can be embargoed).**
1. Produce the archive from the tagged commit, in the repository folder:
   `git archive --format=zip --output=IV_SymbolicRegression-v0.1.zip v0.1`
2. https://zenodo.org → "New upload". Upload the zip and `paper/main.pdf`.
3. Resource type: Software. Title, creators ("Sanchez, Manuel", affiliation Independent researcher),
   description (the abstract plus one line saying the record holds the code, run records and the working
   paper), keywords as above. Licence: MIT (state in the description that `paper/` is CC BY 4.0).
   Version: 0.1. Related works: the SSRN DOI and the MPRA URL once you have them ("is supplemented by").
4. Visibility: "Embargoed" with the date you expect to have reviewed the paper, or "Public" if you post the
   preprint the same day. The DOI exists either way; embargoed files become public automatically on the date.
5. Publish. Zenodo DOIs are permanent; every later version gets its own DOI under one concept DOI.

**B. GitHub integration (automatic from releases; repository must be public).**
1. https://zenodo.org/account/settings/github → switch the repository on.
2. On GitHub, "Releases" → "Draft a new release" from tag v0.1. Zenodo archives it within minutes and
   mints the DOI, reading the metadata from `.zenodo.json` in the repository root.
3. Paste the DOI badge into `README.md` and the DOI into `CITATION.cff`.

## 5. After posting

Record of what is posted: SSRN, submitted and visible 11 October 2026 at https://papers.ssrn.com/abstract=7598359 (DOI 10.2139/ssrn.7598359, registered and resolving by 13 October 2026). Zenodo: published 11 October 2026, DOI 10.5281/zenodo.23304890 (record of the v0.1 archive and the PDF). MPRA: deposited 11 October 2026, awaiting the editor's check. These records are of the first version, which carries the earlier title, "Symbolic IV: Discovering Structural Equations under Endogeneity"; the revised version changes the title (Section 6).

- Put the SSRN DOI, the MPRA URL and the Zenodo DOI into `CITATION.cff` (`identifiers`), into
  `paper/LICENSE.md` (suggested citation) and into the title-page footnote; rebuild and commit.
- Make the GitHub repository public when the first preprint is live, so that the links in the PDF resolve.
- For a double-blind venue later (NeurIPS, ICML), the submitted PDF must carry no names, acknowledgements
  or links to this repository; use an anonymized copy of the repository for that submission.

## 6. Posting the revised version (December 2026)

The author, keywords and JEL codes are unchanged. The title is new (Section 1); the title page of the paper gives
the earlier title next to the date of the first version. The abstract is new: paste the one in Section 1 on every
platform. The paper is now two files: `paper/main.pdf` has 46 pages and `paper/supplement.pdf` has 29; the record of the
earlier evaluations (`paper/record.pdf`, 72 pages, and `paper/record-supplement.pdf`, 176) is in the repository. The
tables and results of the supplement carry an S (`REPLICATION.md` section 6.2 has the results of the paper and, for
the record, the correspondence with the earlier versions; section 6.1 has the tables and figures of all four).

1. Build the two PDFs and check the date on each title page. Tag the release:
   `git tag -a v0.2 -m "Working paper, revised December 2026"` and `git push origin v0.2`.
2. **SSRN.** On the paper's page in https://hq.ssrn.com choose the option to revise the submission, upload
   the new `paper/main.pdf`, replace the title and the abstract and set the revision date. The abstract ID and the
   DOI stay the same; SSRN screens the revision before it replaces the public file. If the form takes one PDF only,
   the supplement is either appended to the paper in a single file or left to the repository and the Zenodo record,
   to which the paper's replication statement points; which of the two is your decision.
3. **MPRA.** If the first deposit was published, open it under "Manage deposits" and deposit the revision
   as a new version of that item, with the new title. If it is still waiting for the editor or was returned,
   replace the file, the title and the abstract in that deposit instead. The same choice about the supplement
   applies.
4. **Zenodo.** Open the record (DOI 10.5281/zenodo.23304890) and choose "New version". Remove the old files,
   upload `git archive --format=zip --output=IV_SymbolicRegression-v0.2.zip v0.2`, `paper/main.pdf` and
   `paper/supplement.pdf`, set the version to 0.2 and the publication date, and replace the title and the
   description with the new title and abstract. The new version gets its own DOI; the concept DOI that covers all
   versions does not change.
5. Afterwards put the new title, the new Zenodo DOI, the version number 0.2.0 and the release date into
   `CITATION.cff` (and the title into `.zenodo.json` and the suggested citation of `paper/LICENSE.md`), add the MPRA
   URL if there is one, and commit.
