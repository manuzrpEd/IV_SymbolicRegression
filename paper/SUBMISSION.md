# Posting the working paper: SSRN, MPRA and Zenodo

What to do, in order, with the text to paste. The working paper is two files, the paper (`main.pdf`, 54 pages) and
a supplement (`supplement.pdf`, 50 pages, numbered with an S), which refer to each other by section, table and
result number. Read `main.pdf` first: at least the abstract, the statements of the results (Section 3) and the
tables of Section 5 (the evaluation). Then tag the release and post. Everything below is done
by you in a browser; nothing is automated. Sections 2 to 4 describe a first posting; the first version was
posted on 11 October 2026 (Section 5), so for the revised paper follow Section 6.

## 0. Before posting

1. Build the two PDFs: `& paper\build.cmd` from PowerShell (or `bash paper/build.sh`). The outputs are
   `paper/main.pdf` and `paper/supplement.pdf`; check that the modification time of both has changed.
2. Commit everything and tag the release, for example:
   `git add -A && git commit -m "Working paper v0.1" && git tag -a v0.1 -m "Working paper, preliminary draft"`.
3. If you register an ORCID iD (free, https://orcid.org), add it to your SSRN, MPRA and Zenodo profiles and
   to the title page (`main.tex`, the `\thanks` footnote) before building. It keeps "Manuel Sanchez" and
   "Manuel Antonio Sanchez Garcia" attached to one record.

## 1. Metadata to paste (identical on every platform)

**Title.** Symbolic IV: Selecting Formulas for Structural Functions under Endogeneity

**Earlier title** (the first version, 11 October 2026). Symbolic IV: Discovering Structural Equations under Endogeneity

**Supplement.** Supplement to "Symbolic IV: Selecting Formulas for Structural Functions under Endogeneity"
(`supplement.pdf`): further theory with its proofs, the experiments on which the method was developed, the four
applications in full, and additional tables. The paper cites it by section and table number, so the two files
belong together; how each platform takes a second file is noted in Section 6.

**Author.** Manuel Sanchez, Independent researcher, manuzrp@gmail.com

**Abstract** (the abstract of `main.pdf`, verbatim, in plain text for pasting):

Symbolic regression returns the formula that best predicts an outcome, which under endogeneity describes the conditional mean and not the structural function. We score candidate formulas with instrumental-variable moment conditions instead: candidates from a squared-error search and from a list of textbook forms are refitted by GMM, one is selected by a GMM model-selection criterion, and an Anderson-Rubin confidence set over the candidate forms reports whether the forms that the data do not reject describe the same function. For a fixed number of instruments and an idealized fit, selection is consistent when a true form is among the candidates, a known result that we restate for formula classes and an event that no result here delivers; if the function is identified within that form, the limiting probability that the forms of the set agree on a function farther than a threshold from the law is at most the level of the test. What the instruments pin down is the function and not the form: in a local model, a wrong form with as many constants as the law whose function is within sampling error of it is selected with a probability that no penalty per constant changes. The evidence is two simulations, each specified in a public commit before its searches were run. In the first, whose laws are all short formulas, the selected formula is closer to the law than a cross-validated sieve IV estimate in 505 of the 688 runs with one regressor; its form is that of the law in 253 of them, and in 16 of the 288 on laws drawn at random; of the 371 runs in which the report says that the candidates agree, 292 are within 0.1 standard deviations of the law, the accuracy fixed in advance, and none of the 80 runs under a weak instrument is so reported. In the second, on eleven laws that no formula of the class represents, the formula is closer than the sieve in 254 of 440 runs and for 6 of the 11 laws, no detectable advantage; of the 200 runs reported as agreeing, 82 are within 0.1 of the law and 161 within 0.2, and with four times the sample 46 of 48 are within 0.2; and the form of thirty further random laws is recovered in none of 180 runs. The procedure thus delivers an estimate of the function that is better than a sieve's when the law is a short formula and no worse in level when it is not, written as a formula whose form is not a finding, with a report whose positive verdict was wrong at its own threshold in 19 of 371 runs in the first simulation, in 6 of 57 on the new random laws and in 39 of 200 on the laws outside the class. On a Mexican expenditure survey two sets of candidates select formulas of opposite curvature for the Engel curve of food at home, each reported as agreeing with its own candidates; the two functions are close over the bulk of the sample.

**Keywords.** symbolic regression; instrumental variables; nonparametric IV; GMM model selection; weak
identification

**JEL codes.** C14 (semiparametric and nonparametric methods), C26 (instrumental variables), C52 (model
evaluation, validation and selection)

**Date.** This version 7 December 2026, the date on the title page of `main.pdf` (the title page of the supplement
says 6 December 2026); first version 11 October 2026. **Status.** Working paper, preliminary draft.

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
platform. The paper is now two files: `paper/main.pdf` has 54 pages and `paper/supplement.pdf` has 50. The results
are numbered differently from the earlier versions, and those of the supplement carry an S (`REPLICATION.md`
section 6.2 has the correspondence; section 6.1 has the tables and figures).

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
