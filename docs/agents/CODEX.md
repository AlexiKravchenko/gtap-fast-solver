# Working with OpenAI Codex

Codex (CLI, IDE extension, desktop app and Codex Cloud) reads `AGENTS.md` by itself; this file adds
what is particular to Codex. Read [AGENTS.md](../../AGENTS.md) first.

## How Codex finds the instructions

- Codex reads the `AGENTS.md` at the repository root and every `AGENTS.md` in the folders between the
  root and the folder it works in, nearer files taking precedence. This repository has, besides the root
  file:

  | File | Holds |
  |---|---|
  | `scripts/AGENTS.md` | the rules for solver code: the identity of prepared folders, the checks after a change |
  | `model/AGENTS.md` | the model files are byte-exact: do not touch them |
  | `docs/AGENTS.md` | `index.html` is a generated, self-contained page |

- Codex reads these files whole into its context, up to a limit on their combined size (32 KiB by
  default, setting `project_doc_max_bytes`). The root file is kept well below that; the long guides in
  `docs/agents/` are **not** loaded by themselves — open them when the table in AGENTS.md says so.
- Codex does not follow links or `@file` imports inside `AGENTS.md`; `CLAUDE.md` is for Claude Code and
  only points back here.

## Sandbox and approvals

With Codex's usual `workspace-write` sandbox, commands may write only inside the repository and have no
network. Three things in this repository meet those limits:

1. **The one-time package installation needs the network.** Run it once yourself before the session,
   or let Codex run it with network allowed:

   ```powershell
   julia --project=package -e "using Pkg; Pkg.instantiate()"
   ```

2. **Julia writes compiled code to its depot** (`%USERPROFILE%\.julia` on Windows, `~/.julia`
   elsewhere), outside the repository: at the first use of the package and whenever `scripts/` changes.
   If a build fails for want of permission, make the depot writable for the sandbox in
   `~/.codex/config.toml`:

   ```toml
   [sandbox_workspace_write]
   writable_roots = ['C:\Users\<you>\.julia']   # or "/home/<you>/.julia"
   # network_access = true                     # only if Codex is to run Pkg.instantiate itself
   ```

3. **Work folders**: the smoke test of AGENTS.md writes to `.work\` inside the repository (ignored by
   git), so it runs in the sandbox as it is. Keep other work folders there too
   (`work = '.work\my_run'` in a `paths_*.toml`, also ignored).

The launchers start child Julia processes and, on Windows, read the free memory and opt the child out of
power throttling through the Windows API. Runs inside Codex's sandbox have not been tried yet: if a
launcher fails there, report the message. A full-database run needs about
50 GB of memory (commit charge) and 25 GB of disk: not a task for a sandbox or a small laptop (32 GB
with a pagefile that can grow is the least it has run on); use the 3×3 example or an
aggregation (`aggregations/README.md`).

## Codex Cloud

Codex Cloud runs tasks in a Linux container. An environment for this repository needs Julia and the
packages installed in its **setup script** (the network is available during set-up):

```bash
curl -fsSL https://install.julialang.org | sh -s -- --yes
export PATH="$HOME/.juliaup/bin:$PATH"
julia --version
julia --project=package -e 'using Pkg; Pkg.instantiate()'
```

and the smoke test, with `/` in the paths:

```bash
printf "database = 'example_3x3'\nwork = '.work/gtap33'\n" > paths_3x3.toml
julia prepare.jl standard --scope example_3x3/scope_3x3.cmf --paths paths_3x3.toml
julia run_fast.jl --name tmsfse --scenario example_3x3/tmsfse.cmf --scope example_3x3/scope_3x3.cmf --paths paths_3x3.toml
```

**Not yet tried on Linux.** The solver has been developed and run on Windows only. Its libraries are
portable (Intel MKL and PARDISO come as Julia packages for Linux x86-64; the launchers' Windows calls
are skipped elsewhere), but the first Linux run should be treated as a test: compare its results with
the values in AGENTS.md and report what differs. A Codex Cloud container also has less memory than the
development machine; the 3×3 example and small aggregations fit, the full database does not.

## Prompts that work

- "Read AGENTS.md and docs/agents/ARCHITECTURE.md, then explain how a closure with swaps reuses the
  standard factor; cite the functions."
- "Run the smoke test of AGENTS.md and report the closing JSON lines and the comparison."
- "Add a launcher option `--foo` following docs/agents/RECIPES.md, 'Add a launcher option'; run
  `--help`, `--dry-run` and the smoke test."
- "Make a 5-region × 5-sector aggregation mapping from the template (`aggregate.jl --write-mapping`) for
  <question>; do not run it (no licensed data in this environment)."

Ask Codex to say which checks it ran and what they gave; a change to `scripts/` without the smoke test is
not finished. When something fails that is not a mistake of use, Codex should offer to draft a GitHub
issue with `report_issue.jl` and leave the submitting to you (AGENTS.md, "When something goes wrong").
Codex's sandbox has no network, so the script only writes the report and the link; you open the link.
