---
name: update-figures
description: Check whether the figures of the CFVTool guide (docs/figures) still show what the library calculates, draw the outdated ones again and correct the text about them. Use it after a change that can alter results or names in src/, interfaces/python/, Examples/lid_driven_cavity.cpp, docs/scripts/generate_figures.py or profiling/solver_performance.png, and when the user asks to check, update or redraw the figures of the guide.
argument-hint: "[check] [figure numbers]"
---

# Update the figures of the guide

Arguments: $ARGUMENTS

- No arguments: check all figures and update the outdated ones.
- Numbers: only these figures.
- `check`: only report (steps 1 and 2). Don't change any file of the repository.

`docs/scripts/generate_figures.py` draws the figures. The curves of figures 8, 9, 13, 14, 15, 17, 18, 20, 22 and 23 are calculated with CFVTool; the other figures are diagrams. The script also copies `profiling/solver_performance.png` to `docs/images/`. The PNG files are committed, and the GitHub workflow doesn't draw them.

Run everything from the root of the repository.

## 1. Build the current library

The build uses the files as they are now, with uncommitted changes. Look at these first with `git status --short` and `git diff -- src interfaces Examples`.

An old build gives old figures, so always run the build, also if the folder exists. Use the folder `build-figures` (ignored by git) and leave the other build folders of the user alone.

Linux, or Windows with a compiler and CMake on the PATH:

```bash
cmake -S . -B build-figures -DCMAKE_BUILD_TYPE=Release -DCFVTOOL_BUILD_PYTHON=ON -DCFVTOOL_BUILD_TESTS=OFF -Dpybind11_DIR="$(python -m pybind11 --cmakedir)"
cmake --build build-figures --config Release --parallel 4 --target cfvtool4py lid_driven_cavity
```

Windows with Visual Studio, in PowerShell. CMake and Ninja are the ones of Qt, as in `.vscode/tasks.json`:

```powershell
$env:PATH = "C:\Qt\Tools\CMake_64\bin;C:\Qt\Tools\Ninja;$env:PATH"; $env:CMAKE_GENERATOR = "Ninja"
.\.vscode\msvc.cmd cmake -S . -B build-figures -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_COMPILER=cl -DCFVTOOL_BUILD_PYTHON=ON -DCFVTOOL_BUILD_TESTS=OFF "-Dpybind11_DIR=$(python -m pybind11 --cmakedir)"
.\.vscode\msvc.cmd cmake --build build-figures --parallel 4 --target cfvtool4py lid_driven_cavity
```

- The first build takes a few minutes. The cavity program is then in `build-figures/Examples` (or `Examples/Release`).
- The scripts need `numpy scipy matplotlib pybind11`. If one is missing, ask the user before you install it. Without pybind11, its source in `3rdParty/pybind11` also works; then leave out `pybind11_DIR`.
- `3rdParty/eigen-5.0.0` must exist. If not, extract it: `cmake -E tar xf eigen-5.0.0.zip` in `3rdParty`.
- Don't enable oneMKL: `lid_driven_cavity` would need its DLLs on the PATH.
- If the build fails, stop and report the error. Don't use an older build.

## 2. Find the outdated figures

```bash
python docs/scripts/generate_figures.py --check --build build-figures
```

Add figure numbers to check only these; `solver_performance.png` is always checked too. All figures take about a minute. The script compares pictures and not bytes, so another compiler gives the same answer. Exit code 1 means that it printed `OUTDATED` for at least one figure; another error ends with a message or a traceback.

Find the cause of every outdated figure before you go on (`git log`, `git diff`). There can be several causes:

- **The results were meant to change**, as the user or a commit message says: update these figures in step 3.
- **Nobody meant to change the results:** this can be a bug in the library. Leave these figures as they are and report the change that caused it; don't hide it with new figures. If such a change also affects a figure of the first group, don't draw that one either.
- **Nearly all figures, also diagrams such as 2, 4, 5, 6 and 11:** the version of matplotlib or its fonts is different, not CFVTool. Tell the user and don't redraw.

The check can't see outdated words in diagrams. If files, functions or classes were renamed or removed, search for the old names in `docs/scripts/generate_figures.py` (mostly figures 1, 16, 18, 19 and 21) and correct them there.

If nothing has to be updated, report that and stop.

## 3. Draw them again

Run the same command without `--check`, with the numbers of the figures to update:

```bash
python docs/scripts/generate_figures.py 14 15 --build build-figures
```

`solver_performance.png` is a copy of the picture in `profiling/` and is always updated. Never run the measurements of `profiling/` for it.

Open every new PNG and compare it with the old one. Get the old one with Bash, because older versions of PowerShell damage it: `git show HEAD:docs/figures/<name> > <temporary file>`. Check that

- curves are complete and stay inside the axes, and titles, labels and legends don't overlap;
- the result makes sense: near the exact solution, no oscillations where the text says there are none;
- numbers and words written in the picture are still right. They are in `generate_figures.py`.

## 4. Correct the text

Search for the file name of every new figure in `docs/**/*.md` (not in `docs/_build`). Read the caption and the text around it, and correct what is no longer true, also mesh sizes and time steps. Keep the number of decimals. These numbers were also calculated with CFVTool:

| Text | Source |
|---|---|
| `docs/tutorials/tutorial_lid_driven_cavity.md`, table of RMS differences | last line of `lid_driven_cavity 100`, `400` and `1000` |
| the same page, number of cells | `N` in `Examples/lid_driven_cavity.cpp` |
| `docs/tutorials/tutorial_convection_tvd.md`, largest errors of central and upwind | the program in that tutorial |
| `docs/theory/03_diffusion_and_averaging.md`, error of `arithmeticMean` | legend of figure 8 |
| `docs/theory/05_convection_diffusion_and_tvd.md`, limiter formulas | `fluxLimiter` in `src/fields/FieldVariables.cpp` |

Run examples in a temporary folder that contains a folder `output`. Never change a number without a calculated value for it.

`docs/images/example_results.png` (README and tutorials page) shows four examples, and `--check` doesn't cover it. If one of these examples changed, say in the report that the user should draw it again with `docs/images/plot_example_results.py`.

## 5. Finish

Run step 2 again. Only figures that you left on purpose may still be outdated. Then run `git status --short` and check that only the expected files changed.

Report the cause, the figures that changed and how, the text that changed, and everything that looks suspicious, such as figures that you left. Don't commit or push; the user does that.
