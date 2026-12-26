# Records of the calibrated Monte Carlo and of the application

`mc.jsonl.gz` holds the records of the Monte Carlo (9,600 lines), compressed because the plain file exceeds the size limit of the host. The programs read `mc.jsonl`; restore it with

    python -c "import gzip,shutil; shutil.copyfileobj(gzip.open('experiments/phase41/mc.jsonl.gz','rb'), open('experiments/phase41/mc.jsonl','wb'))"

The plain file is not under version control (`.gitignore`). Its SHA-256 is in the commit message that added the records.
