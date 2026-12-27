# Working on the studies

Read `AGENTS.md` at the root first: its rules on correctness, conventions and subagents hold here too. [`README.md`](README.md) lists the studies.

- A study answers a question. Write the question, the expectations and the limits down **before** the first run, and do not loosen them afterwards.
- **Before the first fit, list the factors and check the inherited data**, in the log: step 3 of the skill `judge-results`, points 1 and 2. A file whose processing nobody can name is an assumption, not data; go back to the raw data if they exist.
- **Show the author figures early**: as soon as the input data are ready, and again at the first results, two or three plots with one line each, before more runs build on them. The questions they raise steer the study.
- Each study has two texts. `README.md` is for people and follows the skill `technical-docs`: question, work, findings, what is not proven, what is open. `log.md` is the evidence, for agents, and may be dense. Results go to the log first; then correct the page if a conclusion changes.
- **A study is done only with its overview**: at most 10 slides and a short video, which show the test setup and the key input data before the results. The lead agent of the study makes them with the skill `study-overview`.
- Once a question is settled, condense its log and name the last commit with the full text. Never drop a miss or a rejected option, and do not make a result look better.
- Use the public interface of the solver. If something is missing there, make it a general feature with its own `core` ticket.
- Programs stay `cargo run --release --example <name>`; a new one needs an entry in `Cargo.toml`.
- There are no new experiments: measured data are the existing DC04 tests, everything else is simulated or openly published. Each dataset is described in the `AGENTS.md` of the study which makes it: [`dc04`](dc04/AGENTS.md) (measured tests), [`anisotropy_fe`](anisotropy_fe/AGENTS.md) (`hill_dn`, `yld2000_dn`), [`paper_2017`](paper_2017/AGENTS.md). Read the entry before you use the data, also from another study.
