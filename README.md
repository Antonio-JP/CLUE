# CLUE (Constrained LUmping for differential Equations)

CLUE is a Python implementation of the algorithm from the paper [''CLUE: Exact maximal reduction of kinetic models by constrained lumping of differential equations'' (by A.Ovchinnikov, I. Pérez Verona, G. Pogudin, M. Tribastone)](https://arxiv.org/abs/2004.11961).

This software also includes the extension of this algorithm to rational systems from the paper ''Lumping with rational rhs'' (by J. Jacob, A. Jiménez-Pastor, G. Pogudin).

## What is constrained lumping?

Constrained lumping as type of exact order reduction for models defined by a system of ordinary differential equations (ODEs) with polynomial right-hand side.
We will explain it using a toy example. Consider the system

```math
\begin{cases} \dot{x}_1  = x_2^2 + 4x_2x_3 + 4x_3^2,\\ \dot{x}_2  =  4x_3 - 2x_1,\\ \dot{x}_3  = x_1 + x_2 \end{cases}
```

Assume that we are interested **only** in the dynamics of the variable $`x_1`$. An example of constrained lumping in this case would be the following set of new variables

```math
y_1 = x_1 \quad \text{ and } y_2 = x_2 + 2x_3
```

The crucial feature of these variables is their derivatives can be written in terms of $`y_1`$ and $`y_2`$ only:

```math
\dot{y}_1 = \dot{x}_1 = (x_2 + 2x_3)^2 = y_2^2,
```

```math
\dot{y}_2 = \dot{x}_2 + 2\dot{x}_3 = 2x_2 + 4x_3 = 2y_2.
```

Therefore, the original system can be **reduced exactly** to the following system while keeping the variable of interest:

```math
\begin{cases} \dot{y}_1 = y_2^2,\\ \dot{y}_2 = 2y_2. \end{cases}
```

**In general,** constrained lumping is an exact model reduction by linear transformation that preserves a prescribed set of linear combinations of the unknown functions.
For precise definition and more details, we refer to Section 2 of the paper.

## Lumping on rational systems

This software also works with differential systems. As a toy example, consider the following differential system:

```math
\begin{cases} \dot{x} = \frac{y}{x-y},\\ \dot{y} = \frac{x}{x-y}. \end{cases}
```

Here we can consider the new variable

```math
z = x - y
```

and then the derivative of this variable can be written as follows:

```math
\dot{z} = \dot{x} - \dot{y} = \frac{y - x}{x - y} = -1
```

## What does CLUE do and how to use it?

For an interactive version of this minitutorial, see this jupyter notebook.

CLUE implements an algorithm that takes as **input**
* a system of ODEs with polynomial or rational right-hand side
* a list of linear combinations of the unknown functions to be preserved (*observables*)

and **returns** the maximal exact reduction of the system by a linear transformation that preserves given combinations.

We will demonstrate the usage of CLUE on the example above. For more details on usage including reading models from \*.ode files, see tutorial ([jupyter](Tutorial.ipynb), [html](Tutorial.html))

1. import relevant functions from sympy and the class representing systems:

```python
from sympy import vring, QQ
from clue import FODESystem
```

2. Introduce the variables $`x_1, x_2, x_3`$ by defining the ring of polynomials in these variables (``QQ`` refers to the fact that the coefficients are rational numbers, for other options see the tutorial)

```python
R = vring(["x1", "x2", "x3"], QQ)
```

3. Construct the ODE. The right-hand sides must be in the same order as the variables on the definition of the ring

```python
ode = FODESystem([
    x2**2 + 4 * x2 * x3 + 4 * x3**2, # derivative of x1
    4 * x3 - 2 * x1,                 # derivative of x2
    x1 + x2                          # derivative of x3
    ], variables=['x1','x2','x3'])
```

4. Call the method `lumping` providing the combinations to preserve, that is, `[x1]`

```python
ode.lumping([x1])
```

You will get the following result

```
New variables:
y0 = x1
y1 = x2 + 2*x3
Lumped system:
y0' = y1**2
y1' = 2*y1
```

which is the same as we have seen earlier.

## Large examples

Examples of reductions obtained over large systems appearing in the literature (including the ones discussed in the paper) are contained in the [examples](models/) folder. For additional information, see [readme](models/README.md).

## Installing the software

The package CLUE can be install locally by running 

```bash
pip install .
```

in the folder where the repository is downloaded.


## Building

get the latest versions of the mqt-ddsim, qoldder and paulilim submodules
```bash 
git submodule update --init --recursive
```

install the dependencies:
```bash
sudo apt install build-essential cmake libboost-dev
```

Configure:
```bash
cmake -S cpp/clue -B cpp/clue/build -DCMAKE_BUILD_TYPE=Release
```

build:
```bash
cmake --build cpp/clue/build -j 8
```

tests:
```bash
cd cpp/clue/build && ctest
```

To acces the actual experiments, go to ```cpp/clue/build/apps``` with
```bash
cd apps
```

run one experiment:
One experiment type, for sizes n..N, with one method
```bash
./CLUE_main_script <exp> -m <n> -M <N> -r <reps> -t <method>
```
for example:
```bash
./CLUE_main_script sat -m 5 -M 10 -r 1 -t limdd
```



Run one qasm circuit
The same, on a circuit specified with a qasm file
```bash
./CLUE_main_QASM <name> <file.qasm> -m .. -M .. -r .. -t .. [-obs ..]
```
for example:
```bash
printf 'OPENQASM 2.0;\ninclude "qelib1.inc";\nqreg q[3];\nh q[0];\ncx q[0],q[1];\ncx q[1],q[2];\n' > ghz3.qasm
./CLUE_main_QASM ghz3 ghz3.qasm -m 2 -M 5 -r 1 -t limdd -obs 0
```

Compare backends:
DDSIM vs LIMDD on identical instances, as a check
```bash
./CLUE_compare_backends <sat|maxcut|search|benchmark> -m .. -M .. -r .. -seed ..
```
for example
```bash
./CLUE_compare_backends maxcut -m 5 -M 10 -r 1 -seed 42
```

to run all benchmarks, go to ```tests/quantum```
```bash
cd ../../../..
cd tests/quantum
```

Run all benchmarks (table 1 and 2 from the publication):
```bash 
bash table1_cpp.sh
```

```bash
bash table2_cpp.sh | bash
```

Reults are appended to the files in tests/quantum/results, so be sure to backup any old tables and move them out of the folder if you want a fresh start.



print results:
```bash
for f in "[result-cpp]"q_*.csv; do [ -s "$f" ] && ! head -1 "$f" | grep -q '^size,' && sed -i '1i size,bound,name,obs,time_lumping,red. ratio, kappa,time_iterations,time,formula' "$f"; done
```


