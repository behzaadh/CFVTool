# Use CFVTool Without Compiling It

:::{admonition} Who is this page for?
:class: tip
You want to **use** CFVTool, and you don't want to build it from its source code. Choose your language, download the ready package and run your first simulation. You need no knowledge of CMake or C++ for Python.
:::

| You want to write | Get it with | You also need |
|---|---|---|
| **[Python](#python)**, the easiest way | `pip install cfvtool4py` | Python 3.10 or later |
| **[C++](#c)** | a zip file | a C++ compiler for your own program |
| **MATLAB** or **Julia** | no ready package yet, see [how to build them](../reference/interfaces.md) | |

Not sure? Take Python. It has the same functions and the same speed, because the calculations run in C++.

## Python

### Step 1: Install Python

Skip this step if `python --version` already shows 3.10 or later.

::::{tab-set}
:::{tab-item} Windows
1. Download Python from [python.org](https://www.python.org/downloads/) and start the installer.
2. Tick **Add python.exe to PATH** on the first page, then click **Install Now**.
3. Open the Start menu, type `powershell` and press Enter. You type the commands of the next steps in this window.
:::
:::{tab-item} macOS
1. Download Python from [python.org](https://www.python.org/downloads/) and install it.
2. Open the program **Terminal**. You type the commands of the next steps in this window.
3. Make a folder with its own Python packages and switch it on:

   ```bash
   python3 -m venv ~/cfvtool
   source ~/cfvtool/bin/activate
   ```

   Repeat the second line in every new terminal.
:::
:::{tab-item} Linux
1. Open a terminal. On Ubuntu and Debian, install what is missing:

   ```bash
   sudo apt install python3 python3-venv
   ```

2. Make a folder with its own Python packages and switch it on:

   ```bash
   python3 -m venv ~/cfvtool
   source ~/cfvtool/bin/activate
   ```

   Repeat the second line in every new terminal.
:::
::::

### Step 2: Install CFVTool

```bash
python -m pip install cfvtool4py matplotlib
```

`matplotlib` draws the results. Check the installation; this prints the version:

```bash
python -c "import cfvtool4py; print(cfvtool4py.__version__)"
```

### Step 3: Run your first simulation

Flow carries a warm front into a cold channel, while heat also spreads by diffusion. Save this text as `front.py`:

```python
import cfvtool4py as cfv
import matplotlib.pyplot as plt

# 1. Channel of 2 m x 1 m with 100 x 50 cells
mesh = cfv.createMesh2D(100, 50, 2.0, 1.0)

# 2. Boundary conditions: a dphi/dx + b phi = c
#    (the other sides keep a zero gradient)
bc = cfv.createBC(mesh)
bc.left.a, bc.left.b, bc.left.c = 0, 1, 1      # left side: phi = 1 (warm)
M_bc, rhs_bc = cfv.boundaryCondition(bc)

# 3. Velocity and diffusion coefficient
u = cfv.createFaceVariable(mesh, 1.0)          # 1 m/s in x ...
u.yvalue = 0.0                                 # ... and nothing in y
D = cfv.createFaceVariable(mesh, 0.01)         # m^2/s
M = cfv.convectionUpwindTerm(u) - cfv.diffusionTerm(D) + M_bc

# 4. 100 time steps of 0.01 s, starting with phi = 0 (cold)
phi = cfv.createCellVariable(mesh, 0.0)
solver = cfv.PDESolver()
for step in range(100):
    M_t, rhs_t = cfv.transientTerm(phi, 0.01)
    phi = solver.solvePDE(mesh, M_t + M, rhs_t + rhs_bc)

# 5. Results
print("Mean value after 1 s:", phi.interior.mean())
plt.pcolormesh(mesh.facecenters.x, mesh.facecenters.y, phi.interior.T)
plt.colorbar(label="phi")
plt.xlabel("x [m]")
plt.ylabel("y [m]")
plt.show()
```

In the terminal, go to the folder of this file (`cd` and the name of the folder) and start it:

```bash
python front.py
```

It prints a mean value of `0.5075` and opens a picture like panel (a) in [](first_simulation.md). Now change something, for example `D` or the velocity, and run it again. That page also explains each line, for the same program in C++.

### Large problems: use several processor cores

On Windows and Linux with a processor of Intel or AMD, install the package with Intel oneMKL. This is a download of about 250 MB:

```bash
python -m pip install "cfvtool4py[mkl]"
```

You change nothing in your program: CFVTool finds oneMKL and uses its faster solver. `cfvtool4py.hasMKL()` tells whether it was found, and `cfvtool4py.setSolverThreads(8)` sets the number of threads. Use at most the number of cores of your processor. In a [simulation with 62,500 cells](../theory/07_solvers_coupled_and_navier_stokes.md), this took 2.3 minutes instead of 18.7.

## C++

The zip file contains the compiled library, its header files, Eigen, and a small project to start with. You compile only your own program.

### Step 1: Install a compiler and CMake

::::{tab-set}
:::{tab-item} Windows
Install [Visual Studio Community](https://visualstudio.microsoft.com/downloads/) (2022 or later, free) and choose the workload **Desktop development with C++**. CMake is included.
:::
:::{tab-item} Linux
```bash
sudo apt install g++ cmake
```
You need GCC 11 or later.
:::
:::{tab-item} macOS
```bash
xcode-select --install
```
Then install CMake from [cmake.org](https://cmake.org/download/) or with `brew install cmake`.
:::
::::

### Step 2: Download CFVTool

Open the [latest release](https://github.com/behzaadh/CFVTool/releases/latest), download the file for your system under **Assets**, and extract it:

| File | For |
|---|---|
| `CFVTool-…-windows-msvc-x64.zip` | Windows with Visual Studio 2022 or later |
| `CFVTool-…-windows-mingw-x64.zip` | Windows with MinGW (GCC) |
| `CFVTool-…-linux-x64.zip` | Linux with GCC |
| `CFVTool-…-macos.zip` | macOS 11 or later, with processors of Apple or Intel |

The libraries of Visual Studio and MinGW can't be exchanged, so take the one for your compiler.

### Step 3: Run the example

The folder `example` has a complete program: the same warm front as in the Python part.

::::{tab-set}
:::{tab-item} Windows
Open **x64 Native Tools Command Prompt for VS** in the Start menu. Go to the extracted folder, the one that contains `example`, `include` and `lib`, and type:

```bat
cd example
cmake -S . -B build
cmake --build build --config Release
build\Release\simulation.exe
```

You can also open the folder `example` in Visual Studio with **File → Open → Folder** and click the green start button.
:::
:::{tab-item} Linux and macOS
Go to the extracted folder, the one that contains `example`, `include` and `lib`, and type:

```bash
cd example
cmake -S . -B build
cmake --build build
./build/simulation
```
:::
::::

It prints:

```text
Mean value after 1 s: 0.507499
Written: front.vtu
Intel oneMKL found: no
```

Open `front.vtu` in [ParaView](https://www.paraview.org/download/), which is free: **File → Open**, click **Apply**, and choose `phi` in the list of fields.

### Step 4: Write your own program

Change `main.cpp` and build again. To start a new project, copy the folder `example` and correct the path of CFVTool in its `CMakeLists.txt`:

```cmake
cmake_minimum_required(VERSION 3.14)
if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Debug or Release" FORCE)
endif()
project(MySimulation LANGUAGES CXX)

# Your folder of CFVTool
list(APPEND CMAKE_PREFIX_PATH "C:/libraries/CFVTool-1.0.0-windows-msvc-x64")
find_package(CFVTool 1.0 REQUIRED)

add_executable(simulation main.cpp)
target_link_libraries(simulation PRIVATE CFVTool::CFVTool)
```

Use `Release` for real calculations. `Debug` checks array indices, but is many times slower.

:::{dropdown} Without CMake
Call the compiler in the folder with `include` and `lib`:

```bat
rem Visual Studio
cl /EHsc /O2 /MD /std:c++17 /DEIGEN_MAX_ALIGN_BYTES=16 /I include\CFVTool /I include\eigen3 example\main.cpp lib\CFVTool.lib
```

```bash
# GCC or Clang
g++ -std=c++17 -O2 -DEIGEN_MAX_ALIGN_BYTES=16 -Iinclude/CFVTool -Iinclude/eigen3 example/main.cpp -Llib -lCFVTool -o simulation
```

On Linux with an older system (glibc before 2.34), add `-ldl`.
:::

### Large problems: use several processor cores

Install [Intel oneMKL](https://www.intel.com/content/www/us/en/developer/tools/oneapi/onemkl-download.html) (free, for Windows and Linux with a processor of Intel or AMD). You don't have to compile your program again: it finds oneMKL in the standard folder of the installer. The example then prints `Intel oneMKL found: yes`.

## If something doesn't work

| Message or problem | Solution |
|---|---|
| `python` is not recognized, or Windows opens the Microsoft Store | Install Python again and tick **Add python.exe to PATH**. Then open a new PowerShell window. |
| `No matching distribution found for cfvtool4py` | Your Python is older than 3.10 or a 32-bit version. Check it with `python -VV`. |
| `externally-managed-environment` (Linux, macOS) | Make and switch on a virtual environment, see step 1. |
| `No module named cfvtool4py` | Another Python runs your file. Install the package with `python -m pip`, where `python` is the command that starts your program. |
| `hasMKL()` gives `False` | Is the package `mkl` installed in this Python? If oneMKL is in an unusual folder, call `setMKLFolder("...")` with the folder of `mkl_rt` before the first solver. |
| `Could not find a package configuration file provided by "CFVTool"` | The path in `CMAKE_PREFIX_PATH` must be the folder that contains `include` and `lib`. Use `/` also on Windows. |
| `build\Release\simulation.exe` doesn't exist | Your CMake is older than your Visual Studio and used another build tool. Start `build\simulation.exe`. |
| `LNK2038: mismatch detected` or `undefined reference` | The library belongs to another compiler. Take the zip file for your compiler, and a 64-bit build. |

Something else? [Write an issue](https://github.com/behzaadh/CFVTool/issues) with the full message, your system and your version of Python or of the compiler.

## Next steps

- [](first_simulation.md) explains the program of this page line by line.
- [Tutorials](../tutorials/index.md) show larger problems.
- [](../reference/api_cheatsheet.md) lists all functions.
