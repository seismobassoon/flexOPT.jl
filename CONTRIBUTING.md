# Contributing to flexOPT.jl

Questions, bug reports, new applications and new equations are welcome.

## Ask a question or get help

[Open an issue](https://github.com/seismobassoon/flexOPT.jl/issues) and describe what you want to compute.
If flexOPT.jl could be useful for your project, please get in touch the same way: Nobuaki Fuji is happy to collaborate.

## Report a problem

First run the control benchmarks (`julia --project=. test/runtests.jl`, see [`test/README.md`](test/README.md)).
Then open an issue with:

* what you ran, what you expected and what you got (the whole error message);
* the output of the control benchmarks;
* the Julia version, the machine, and the commit (`git rev-parse --short HEAD`).

## Propose a change

1. **Changes in `src/`: open an issue first.** The core library is shared ground, and nothing in it is modified without the
   explicit approval of Nobuaki Fuji. Say which file, what change, and why, then wait for the answer.
2. Work in a fork or a branch, and open a pull request to `main`. Code that does not belong to the core goes in:
   * `application/`: one folder per equation or output, run with one command;
   * `dev/<sub_project>/`: work in progress, with a `README.md` giving the plan and the status;
   * `helpers/`: reusable functions outside `src/`;
   * `notebooks/`: step-by-step exploration.
3. Run the quick control benchmarks before the pull request, and the full level (`test/runtests.jl full`) after a change of
   `src/cutCells` or `src/motorsOPT/famousEquations.jl`.
4. A new numerical development comes with a benchmark that has an exact solution
   ([how to add one](test/README.md#for-developers)). Reference values change only with Nobuaki Fuji's approval.

## AI assistants

They may be used. Say so in the pull request (which tool, for what), and check what they produce yourself: you are responsible for it.
Assistants must follow [`CLAUDE.md`](CLAUDE.md), which also forbids changing `src/` without approval.

## Licence

flexOPT.jl is distributed under the GPL-3.0-or-later with an attribution term ([`LICENSE`](LICENSE)). By contributing, you agree
that your contribution is distributed under the same terms. Code taken from another project must keep its copyright notice: add it
to [`LICENSES/`](LICENSES/).
