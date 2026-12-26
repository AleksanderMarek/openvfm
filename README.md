# OpenVFM

OpenVFM is a fast program for material identification with the virtual fields method (VFM). It finds the parameters of a material model from full-field measurements of a mechanical test. A simple model takes milliseconds, and an anisotropic model with 10 parameters takes a few seconds or less.

The project has two aims. The first is a fast and accurate solver for the VFM. The second is an experiment: we want to know how far coding agents can take such a program under the guidance of an expert.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/figures/readme-dark.webp">
  <img alt="A cross-shaped sheet specimen with four holes floats at the top, coloured by its strain. Two arrows show that it is pulled along one axis. Threads fall from its points to dots on a smooth, rounded solid below, the fitted yield surface. A larger transparent bubble around it is the first guess. The text says: 10 parameters in under a second." src="docs/figures/readme-light.webp" width="100%">
</picture>

*From the strain field of a simulated test without noise (top), the program finds the yield surface of the material (bottom), where each dot is the stress at one point of the specimen and the bubble is the first guess. This fit of 10 parameters took about 0.6 s.*

## What the virtual fields method does

Standard material tests use specimens with a simple stress distribution, for example in tension or bending. The stress at any point can then be calculated directly from the measured force. Each test, however, shows the material in only a few stress states.

Full-field measurements such as digital image correlation (DIC) allow specimens with more complex shapes. One test then contains many different stress states. However, the stress can no longer be calculated from the force alone, so we need an inverse method to find the material parameters.

The VFM is such a method, and it can be used with any material model. It calculates the stress from the measured strain with trial values of the material parameters. It then checks whether this stress is in equilibrium with the measured force. For this check, it uses the principle of virtual work. For a slow test and small strain, the principle is:

```math
\int_V \boldsymbol{\sigma} : \boldsymbol{\varepsilon}^* \, dV = \int_S \mathbf{T} \cdot \mathbf{u}^* \, dS
```

The left side is the internal virtual work, which contains the calculated stress **σ**. The right side is the external virtual work, which contains the measured load **T** on the surface of the specimen. The virtual displacement **u**\* and its strain **ε**\* are not measured. We choose them, and each choice gives another equation.

With the correct parameters, both sides are equal for every virtual field and at every load step. Measured data contain errors, so the VFM looks for the parameters **p** with the smallest total difference:

```math
\min_{\mathbf{p}} \; \sum_{\text{load steps}} \; \sum_{\text{virtual fields}} \left( W_\text{internal}(\mathbf{p}) - W_\text{external} \right)^2
```

The diagram shows the complete procedure:

```mermaid
flowchart TD
  A["Measure displacements with DIC"] --> B["Calculate strain"]
  B --> C["Calculate stress with the current parameters"]
  P["First guess of the parameters"] --> C
  C --> D{"Is the stress in equilibrium<br/>with the measured force?"}
  D -- No --> E["Change the parameters"]
  E --> C
  D -- Yes --> F["Material parameters found"]
```

An alternative method is finite element model updating, which repeats a finite element simulation until it agrees with the test. The VFM needs no such simulation, so it is much faster.

## What this program can do

- It reads displacements from DIC with one or two cameras and calculates the strain. It also accepts strain which was calculated elsewhere.
- It treats small strain and large deformation.
- It fits one test, or several tests together.
- It uses the uniform virtual field, virtual fields of your own, or sensitivity-based virtual fields (SBVFs), which the program calculates.
- It can be used from the command line and from Python.

The case study of this project is the plasticity of sheet metal, because measured data are available for it. The program therefore contains the yield criteria of von Mises, Hill48 and Yld2000-2D, with four hardening laws. The Young's modulus and the Poisson's ratio are inputs: they are identified separately, from elastic images.

The [glossary](GLOSSARY.md) explains the terms.

## How accurate and how fast it is

**Accuracy.** We test the solver on simulated tests, because their true parameters are known. If the solver receives the exact strain, the yield stress and the hardening modulus are correct within 0.1%. With displacements from DIC images, the errors are up to about 2% on a specimen with wide notches. With tight notches they are larger, about 3% for the yield stress and 6% for the hardening modulus. The reason is the calculation of strain near the edges, which is an [open problem](docs/open-problems/strain-near-edges.md).

**Speed.** With 16896 points and 50 load steps, an identification takes 9 ms with the uniform virtual field and about 50 ms with SBVFs, on a laptop. The MATLAB program of 2020 needed several minutes for the same data.

A model for anisotropic sheets needs more time. We fitted Yld2000-2D, with 10 parameters, to three simulated tests together. Their displacements come from DIC on images with realistic noise, and each test has 26347 points and 50 load steps. One identification takes 1 to 2 s on a desktop computer. We started it from 12 different points, and all of them led to the same material. The yield stress is correct within 0.5% at 0, 45 and 90 degrees to the rolling direction. The r-value is less accurate: at 0 degrees it is 1.84 instead of 1.91, mostly because the strain calculation smooths the displacements.

More times are in [Speed of the solver](docs/speed.md).

## First steps

You need Linux and Rust. [Setup](docs/setup.md) has the details, and lists what the other parts of the project need.

```sh
git clone https://github.com/AleksanderMarek/openvfm.git
cd openvfm
cargo build --release
```

Then try the program on our public dataset, which is [on Zenodo](https://doi.org/10.5281/zenodo.25641009). Its [description](scripts/dataset/dataset.md) lists the files and the true parameters. These are simulated tests, so the correct answer is known:

```sh
python3 scripts/dataset/download.py    # about 200 MB, into data/
cargo run --release -- data/vfm_dataset_1.0/von_mises/noisy --hardening ludwik --fields total
```

The program prints the yield stress `Y0` and the two hardening parameters `K` and `n`, with their errors against the truth. A more demanding example fits an anisotropic model with 10 parameters to three tests at once:

```sh
cargo run --release -- data/vfm_dataset_1.0/yld2000 --yield yld2000 --hardening ludwik --fields total
```

[An anisotropic material from three notched tests](docs/yld2000-demonstration.md) explains this example and its result.

**With your own test**, put the coordinates, the displacements and the force in one folder, as described in [Use of the command line](docs/usage.md):

```sh
cargo run --release -- path/to/test --thickness 1.5 --youngs-modulus 200000 --poisson-ratio 0.3 --fields total
```

## Documentation

| If you want to | Read |
|---|---|
| install the program | [Setup](docs/setup.md) |
| identify parameters from the command line | [Use of the command line](docs/usage.md) |
| identify parameters from Python | [Python package](python/README.md) |
| prepare your own measurements | [Preparing measured data](docs/data-preparation.md) |
| see what the program finds for an anisotropic material | [Three notched tests](docs/yld2000-demonstration.md) |
| follow one test through the whole chain, from the finite element model to the flow curve | [One test through the whole chain](docs/demonstrator.md) |
| understand how the project got here, and what is not solved | [History](docs/history.md) and [open problems](docs/open-problems/strain-near-edges.md) |
| know what we learned about accuracy, noise and speed | [Lessons](docs/lessons/README.md) |
| look up a unit, an axis or a sign | [Conventions](docs/conventions.md) |
| read or change the code | [Architecture](docs/architecture.md) and [Development](docs/development.md) |
| see the solver applied to a material or a specimen | [Studies](studies/README.md) |
| know the literature | [Notes on papers](docs/literature/README.md) |

You can read all pages in a browser, with the reference of the Python package:

```sh
uv run --project python --group docs mkdocs serve    # then open http://127.0.0.1:8000
```

The folder `docs/agents` and the file `AGENTS.md` are written for coding agents. Planned work is in the [issues](https://github.com/AleksanderMarek/openvfm/issues).

## Licence

The program is under the [MIT licence](LICENSE). The original MATLAB code in [`reference/matlab`](reference/matlab/README.md) comes from the PhD of the author and is under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The public dataset is under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). If you use it, please cite it: A. Marek, *Virtual tests for the Virtual Fields Method*, version 1.0, Zenodo, 2026, [10.5281/zenodo.25641009](https://doi.org/10.5281/zenodo.25641009).
