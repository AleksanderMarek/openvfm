# pyvale is a core dependency for images and DIC

Decided by the author, 2026-12-23.

The full chain is FE, speckle pattern, images, DIC, identification. We use [pyvale](https://github.com/Computer-Aided-Validation-Laboratory/pyvale) (MIT) to make images from deformed FE meshes, and for DIC, as before. We do not write our own renderer. Speckle patterns come from the author's `speckle` library, whose own Blender rendering we do not use.

**Why.** pyvale already renders FE meshes with displacements for DIC, with its own rasteriser Riley or with Blender, and is actively developed. `speckle` has a pattern type that pyvale lacks. Writing and verifying a renderer would take effort away from identification.

**Consequences**

- pyvale changes quickly, so its version is pinned (`scripts/dic/pyproject.toml`) and raised on purpose, with the DIC results compared before and after.
- It is a dependency of the Python side. The Rust solver builds and runs without Python.
- Its accuracy for our specimens was measured in issue 19 and suffices: see "Images by Riley" in `docs/agents/records/riley-images.md`.
- Camera noise on images is in neither library. It lives in `scripts/dic/camera.py`.
- In documents we refer to pyvale as a project, not to its authors.
