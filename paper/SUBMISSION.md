# Posting the working paper: SSRN, MPRA and Zenodo

What to do, in order, with the text to paste. The working paper is two files, the paper (`main.pdf`, 37 pages) and
a supplement (`supplement.pdf`, 77 pages, numbered with an S), which refer to each other by section, table and
result number. The record of the earlier evaluations (`record.pdf`, 72 pages, and `record-supplement.pdf`, 176 pages:
the working paper of 19 December 2026 with a new title page) is built with them; the paper refers to it as part of the
replication package in the repository. Read `main.pdf` first: at least the abstract, the steps of the procedure
(Section 2.2), the statements of the results (Section 2.5), the study of the tests (Section 4), the study with two
regressors calibrated to the Mexican survey (Section 5), the study with one regressor (Section 6), the applications
(Section 7) and the two simulation studies with one to three regressors (Section 8). Then tag the release and post. Everything below is done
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

**Title.** Do Searched Closed Forms Help under Endogeneity? Specification Tests and a Benchmark with a Control Function

**Earlier titles.** The first version, 11 October 2026, posted on SSRN and archived on Zenodo: Symbolic IV: Discovering Structural Equations under Endogeneity. Drafts of 6 to 19 December 2026, in the repository only: Symbolic IV: Selecting Formulas for Structural Functions under Endogeneity. Later drafts of December 2026, in the repository only: Symbolic IV: Selecting Economic Functional Forms under Endogeneity

**Supplement.** Supplement to "Do Searched Closed Forms Help under Endogeneity?"
(`supplement.pdf`): for the study with two regressors, the design in detail, the expectations with their outcomes and
the tables on the variants, the searches and the sensitivity; further results on the Engel samples (units, a covariate,
shape); the expectations of the study with one regressor with their outcomes, and further tables; the two simulation
studies of Section 8 as they were specified, for a rule that reports the first-ranked formula, in full; the study of the
tests at fixed forms, cell by cell; the food Engel curves with the first-ranked formula; the data of the Mexican survey; the assumptions with remarks
on them; the proofs; and a table of every table and figure with its program and records. The paper cites it by
section and table number, so the two files belong together; how each platform takes a second file is noted in Section 6.

**Author.** Manuel Sanchez, Independent researcher, manuzrp@gmail.com

**Abstract** (the abstract of `main.pdf`, verbatim, in plain text for pasting):

Applied work takes elasticities from functional forms chosen in advance, and under endogeneity a form cannot be chosen by fit. We ask whether searching for closed forms helps. Under a control-function condition, our procedure estimates forms from a library and from symbolic regression, puts the five best by BIC to two specification tests whose variances allow for the estimated first stage, and reports the average of those that pass, or a spline when none does, with a bootstrap interval that repeats the tests. At fixed forms, with a first-stage R-squared of at least 0.18 and 500 to 4,000 observations, the tests reject a true form in 2 to 6% of samples at the 5% level. In a Monte Carlo study calibrated to a Mexican household survey and specified in advance, the procedure without the searches has 0.85 to 1.16 of the median error of a polynomial in logs chosen by BIC with 2,000 households and less error than a spline; with 8,000 it has less error than the polynomial and up to 27% more than the spline. Its interval for an elasticity covers in 92% of replications for listed forms and 85% for others; the polynomial's in 86% and 66%, a post-lasso's in 97% and 94%. With the searches, on 40 replications a cell, the error is unchanged or higher for listed forms and lower for a compact formula on no list. When the control function lies outside its spline the procedure does worse than least squares, and its check does not detect this. On the full survey the tests reject every form for six of eight budget shares.

**Keywords.** functional form; control function; symbolic regression; specification tests; model
averaging; instrumental variables; elasticities; Engel curves; pre-specified simulation

**JEL codes.** C14 (semiparametric and nonparametric methods), C26 (instrumental variables), C52 (model
evaluation, validation and selection), C63 (computational techniques; simulation modeling)

**Date.** This version 29 December 2026, the date on the title page of `main.pdf` (the title page of the supplement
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

The author is unchanged; the title, the abstract, the keywords and the JEL codes are new (Section 1); the title page of the
paper gives the earlier titles next to the date of the first version. Paste the abstract of Section 1 on every
platform. The paper is now two files: `paper/main.pdf` has 37 pages and `paper/supplement.pdf` has 77; the record of the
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
