# The model that comes with the solver

This folder holds the standard GTAP model, version 7, already compiled. `run_fast.jl` and `prepare.jl` use it
unless another model folder is named, so nothing of GEMPACK is needed to prepare a database or run a scenario.

| File | What it is | Where it comes from |
|---|---|---|
| `gtapv7.tab` | The model file: "GTAP Model Version 7, August 2023" (Corong and others, 2017) | Published by the Center for Global Trade Analysis, Purdue University, as a public download: resource "Standard GTAP version 7 (GTAPv7) model files", https://www.gtap.agecon.purdue.edu/resources/res_display.asp?RecordID=6438, linked from the current-model page https://www.gtap.agecon.purdue.edu/models/current.asp (accessed 8 December 2026) |
| `gtapv7.sti` | The condensation of the model: which variables are omitted, substituted out and backsolved, written as stored input for TABLO | Comes with the model file |
| `gtapv7.axt`, `gtapv7.axs` | The compiled model: the two files that TABLO, the compiler of GEMPACK, wrote when it compiled the two files above (TABLO Version 7.0 of GEMPACK Release 12.1.004, on 18 December 2023, as the files themselves say) | TABLO |
| `standard.cmf` | The base command file: the standard closure of the model. The launcher puts it in front of every scenario file | This solver |

The solver reads the equations of the condensed model from `gtapv7.axt` and `gtapv7.axs`, the formulas of the
coefficients and the list of data to read from `gtapv7.tab`, and which variables are condensed out from
`gtapv7.sti`. It runs no GEMPACK program.

SHA-256 of the files (a prepared closure belongs to the model with exactly these files):

```text
bbff19fdfaaed0615f736b377d57c1a534958850de24d328dad1236456243b1c  gtapv7.tab
9e4350511b2afb18f8d59ac5eaac8647915c0f1afd1ef62991a0f104ec85c1cf  gtapv7.sti
4c16c5841c56aabbb66430aa2c1a7960d724ada39eea184d522e40d277da8b28  gtapv7.axt
eb85d58ad8643257870c089e9a96cbb4b54dcdebfe7859f82059792c1f0a69d2  gtapv7.axs
b7561b3e238ed8cef793ba4e7c3090ac7992949f2e875166962f4b92393a47a6  standard.cmf
```

Keep the files as they are, byte for byte: a change in a single byte makes the solver treat every prepared
closure as made for another model. For a git repository, `..\.gitattributes` tells git to leave the line
endings of the five files alone.

## A changed model: the option that needs TABLO

Someone who wants to change the model changes the model file and compiles it again. That is the one thing for
which GEMPACK, with its compiler TABLO, is needed.

1. Copy this folder to a place of your own and change `gtapv7.tab` there. Keep the file names.
2. Compile the model in that folder with TABLO, with the condensation of `gtapv7.sti`:

   ```powershell
   tablo -sti gtapv7.sti
   ```

   TABLO writes `gtapv7.axt` and `gtapv7.axs` anew. It also writes a Fortran program (`gtapv7.for`), which the
   solver does not use: nothing has to be compiled or linked after TABLO. This needs a GEMPACK licence with
   which TABLO may write a program (the condensation file ends with `wfp`), that is, a source-code licence
   that is valid and activated. With an executable-image licence TABLO writes the auxiliary files of GEMSIM
   instead; whether the solver reads those has not been tried.
3. Name the folder, in `paths.toml` or for one call:

   ```toml
   model = 'C:\gtap\my_model'
   ```

   ```powershell
   julia prepare.jl standard --scope scenarios\scope_standard.cmf --model-dir C:\gtap\my_model --out D:\gtap_work\prepared\my_model
   ```

   ```powershell
   julia run_fast.jl --name test --scenario scenarios\eu_tha_standard.cmf --scope scenarios\scope_standard.cmf --model-dir C:\gtap\my_model --standard D:\gtap_work\prepared\my_model
   ```

4. Prepare again. A prepared closure belongs to the model it was made with: the solver compares the files of
   the model with those the closure was prepared for and stops if they differ.

If the folder has a `standard.cmf` of its own, that is the base command file; otherwise the one of this folder
is used, which fits as long as the changed model keeps the variables of the standard closure.

What has been tried and what has not:

- Tried: a copy of this folder named with `--model-dir` gives the same command files as the model that comes
  with the solver, and a folder without the two TABLO files is refused with a message that says what is
  missing (dry runs, `..\..\..\2026_12_03_003_preloaded_gtap_model`).
- Not tried: a model that was changed, and a model compiled with another release of GEMPACK than 12.1. The
  solver reads what the standard GTAP model, version 7, uses of the TABLO language and of the two compiled
  files; a change that brings in other constructs may not be read.
- Tried and not possible on the machine the solver was developed on (3 December 2026): compiling the standard
  model afresh. TABLO of GEMPACK Release 12.2 stops there at once, because the licence file of that machine is
  an installer-generated executable-image licence that has expired and is not activated.
- Ready for whoever has the two files from a machine with a full licence: `read_compiled.jl` in the `code`
  folder of `2026_12_03_003_preloaded_gtap_model` reads two model folders with the solver's own readers and
  compares them item by item, in a few seconds and without GEMPACK. For the files of this folder it counts 39
  sets, 594 coefficients, 268 variables, 218 equations, 618 formulas, 375 blocks of the condensed matrix,
  72 backsolves and 495 constant factors.

## Why the model files are here

The model file and the compiled files are the work of the Center for Global Trade Analysis and of GEMPACK's
compiler. The Center distributes the model source (the .TAB, .STI and .CMF files of the standard GTAP model
and its variants) publicly at no cost (the resource record above), and the equations are designed to be open
so that researchers can inspect, adapt and replicate model specifications, provided the model documentation
is properly cited. This repository redistributes the files unchanged, with that citation:

Corong, E. L., T. W. Hertel, R. A. McDougall, M. E. Tsigas and D. van der Mensbrugghe (2017). The standard
GTAP model, version 7. *Journal of Global Economic Analysis*, vol. 2, No. 1, pp. 1–119.
https://doi.org/10.21642/JGEA.020101AF
