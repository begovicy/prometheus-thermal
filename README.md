<p align="center">
  <img src="assets/cover.png" width="100%" alt="prometheus-thermal research project cover" />
</p>

# prometheus-thermal

Conservative transient heat-conduction experiments for layered thermal storage, insulation and materials research. A dependency-free, one-dimensional finite-volume solver with implicit integration, interface thermal resistance and reproducible analytical benchmarks.

## Features

- Nonuniform, cell-centered meshes composed of material layers.
- Constant thermal conductivity and volumetric heat capacity.
- Fixed-temperature and inward-flux boundaries; distributed volumetric heat sources.
- Backward Euler and Crank-Nicolson integration with reusable tridiagonal factorization.
- Energy balance residuals and SHA-256 configuration digests.
- Analytical cosine-mode convergence and composite steady-state resistance checks.

## Run

Python 3.10+.

```sh
python -m unittest -v
python thermal.py benchmark
python thermal.py simulate examples/layered.json --output result.json
```

All units are SI. Temperatures are Kelvin, conductivity W/(m K), capacity J/(m^3 K), and boundary flux W/m^2 positive inward. Energy is sensible energy relative to 0 K per square meter of cross section in this constant-capacity model. The model does not compute latent heat or absolute thermodynamic internal energy.

See [numerical method](docs/numerics.md) for the discretization and verification. Example material constants are illustrative rather than measured or qualified data.

## Scope and safety

One-dimensional planar conduction, constant material properties, no phase change, thermal radiation, fluid flow, contact resistance, geometry change or electrochemistry. Crank-Nicolson can oscillate with large timesteps; use refinement and backward Euler when appropriate. Conservation is necessary but not sufficient for accuracy. No hardware design, battery safety, aerospace or medical certification. Do not use for safety-critical thermal engineering without expert validation.

MIT licensed; public source and tests. See [security policy](SECURITY.md).

## Computational demonstration

![Transient heat conduction across two illustrative material layers.](assets/demo.gif)

Transient heat conduction across two illustrative material layers. This animation is generated from the implementation and its documented example, not a measured physical or clinical experiment. [MP4 video](assets/demo.mp4) | [Result still](assets/result.png) | [Open media generation source](https://github.com/begovicy/begovicy/blob/main/tools/render_media.py).

## Actual command-line output

![Captured output from a real execution of the CLI](assets/cli-preview.png)

This image renders an excerpt of actual output, not a separate graphical interface. [Full captured output](assets/cli-output.txt) · [Reproduction script and example fixtures](https://github.com/begovicy/begovicy/blob/main/tools/capture_cli.py). The capture uses public or fabricated example inputs; temporary directory paths are redacted.
