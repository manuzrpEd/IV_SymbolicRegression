# Long jobs that restart by themselves

Every long computation of this project is run so that an interruption (a reboot, a crash of a worker, a closed
session) costs only the unit in progress:

- the script resumes from its own records (it skips what is already written);
- a `.cmd` chain in this folder runs it, retries when a worker dies, and writes a `done` file at the end;
- a `*.job.json` file describes the job (name, done file, a text that identifies its processes, the chain);
- `resume_all.ps1` starts every described job that is neither finished nor running. A shortcut in the user's
  Startup folder runs it at logon; it can also be run by hand: `powershell -ExecutionPolicy Bypass -File jobs\resume_all.ps1`.

To retire a job, delete its `.job.json` file. `resume.log` records each start.
