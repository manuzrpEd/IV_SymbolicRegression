# Referee round with other models

This folder holds what is needed to ask other language models for a referee report on the paper, and their answers.

- `paper-anonymous.pdf`: the paper without the author's name, e-mail, ORCID or the repository address. It is built
  from `paper/main.tex` by removing those four items and nothing else.
- `referee-prompt.txt`: the instruction to paste, unchanged, with the PDF attached.
- `responses/`: one file per model with its full reply.

## How to run it

For each of Grok, Gemini and ChatGPT, in a new conversation with no earlier context:

1. Attach `paper-anonymous.pdf`.
2. Paste the whole of `referee-prompt.txt` as the message.
3. Save the complete reply, unedited, as `responses/grok.md`, `responses/gemini.md` or `responses/chatgpt.md`
   (plain text or Markdown; a PDF export is fine too, under the same name with `.pdf`).
4. At the top of the file add two lines: the model and version as the site shows it, and the date.

If a model says it could not read the whole PDF, or its reply stops short, note that at the top of the file instead
of asking again in the same conversation; a second attempt goes in a new conversation and a second file
(`grok-2.md`).
