# Notes for coding agents

- **The package.** Code in `src/gcpaths/`. `README.md` lists the functions, the command line and the input tables;
  `docs/methods.md` gives every definition. Tests: `python -m pytest`.
- **A whole study with the package.** To take a set of weighted residue graphs through the analysis and write it up
  (input tables, the runs, checks of the outputs, summary tables, figures, a report whose numbers are all computed
  twice), follow the skill in [.claude/skills/gcpaths-report/SKILL.md](.claude/skills/gcpaths-report/SKILL.md). Read
  that file first. It says which of its references and scripts belong to each stage, and it records the decisions
  that were already made, so that the work can go ahead without asking for them again. Its scripts work for any
  system and are driven by the input tables and one `study.json`; they are not edited for a study.
- **Using the package in a study.** Use it from a clone at a recorded commit, or install it. Do not edit the package
  or the scripts of the skill for a study, and keep study code, data and reports outside this repository.
- **Changing this repository.** [CONTRIBUTING.md](CONTRIBUTING.md) has the rules and the tests: `python -m pytest`
  for the package, `bash .claude/skills/gcpaths-report/tests/selftest.sh` for the scripts of the skill. Nothing from
  a real study goes into this public repository.
