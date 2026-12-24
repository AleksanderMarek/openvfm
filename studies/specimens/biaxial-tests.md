# Which test configurations beyond one tensile axis?

Literature study for issue #47, 2026-12-24. No simulation was done. The work is simulation only, so tests are ranked by information, by error after virtual DIC, and by how far a simulation can be trusted. Statements without a mark are from the cited source; *Inference* marks our own conclusions. "Here" means this repository, with the place. Sources and how far each was read are at the end. Revised the same day after reading [12] in full, which adds candidate E.

## Short answer

- **No study found shows that a cruciform beats several notched tests at equal effort.** None made that comparison. The nearest one has a perforated cruciform ahead of one notched test: 3.7% against 10.0% mean error of the `alphas` with synthetic DIC, 7.1% against 10.6% on real tests [5].
- **If the model is right, we hardly need a biaxial test.** On a Yld2000-2D material, notched tests at 30, 45 and 60° return the equibiaxial yield stress within 0.19% on exact data and 0.1% after stereo DIC, although no test gets near that state ([log](../anisotropy_fe/log.md), "Hill48 fitted to a Yld2000-2D material"). The formula carries it there.
- **If the model is wrong, we do.** Hill48 fitted to the same three tests is 5% low at equibiaxial tension, and the force shows 0.2% misfit. *Inference*: the value of a biaxial test is to turn that hidden error into a visible residual. It should be judged by that, and not only by parameter errors with the right model.
- **The common perforated cruciform sees less than its name says.** Its stress states cluster between uniaxial tension and plane strain at 45° to the arms [4], and with all `alphas` free only α7 was reliable [1].
- **A cruciform can fail on r-values.** On real AA5086 a notched cruciform gave good yield stresses but too low an r-value at 90°, and wrong ears of a drawn cup. An out-of-plane test on the same sheet did better on both [7].
- **What VFM lacked in a cruciform was shear, not equibiaxial tension.** The only study which identified parameters with VFM [12] used exact virtual data and three hand-made fields. With RD along the arms, the fit is weakest for tension at 45°: Hill48 N is 26% off with small corner notches and 1% with larger ones. On an aluminium the best shape still gave r45 = 0.84 instead of 0.39, because strain localised in the arms.
- **Recommendation** (*inference*): simulate three cruciforms with cut-outs in full thickness, on exact fields: the perforated one, cut along and at 45° to the rolling direction, the four-ligament one, and the notched one of [12]. Compare them with three notched tests, and with one notched test plus the bulge test. Stop there if they do not win by the rules below.
- **No open full-field data of a biaxial test on sheet metal with both forces were found.** Good open data exist for uniaxial heterogeneous tests, plane strain and shear.

## Comparison

"Id." says whether material parameters were identified from full fields.

### In the plane, two axes

| Configuration | States and directions | Plastic strain, and what fails first | Plane stress, DIC | Id., error, DIC included? |
|---|---|---|---|---|
| **Slotted cruciform, ISO 16842** | One uniform biaxial state per force ratio, axes along the arms | A few percent: slit ends concentrate stress [14]. One lab used it below 5% and a tube test beyond [15] | Good. Flat | Not made for it: stress is force over section. Little information per test |
| **Thinned centre**, no slits, notched corners [16] | Near equibiaxial to plane strain, by displacement ratio | More in the centre, but the largest strain is near the notches and fracture starts there. An arm at least 5 times thicker than the centre is needed for the centre to be the most stressed [14] | Fails around the pocket. A pocket on one side can bend [14] | Forces and strain paths predicted; no inverse identification in it. A load path study on simulated data with noise: [13] |
| **Notched cruciform**, full thickness [7, 8, 12] | Equibiaxial in the centre, plane strain, uniaxial tension at the edge | 0.24 to 0.31 at the notch edge, virtual [12]. Necks at the notches while the centre has little strain | Good. Flat | Yes, FEMU, real AA5086: yield stresses right, r90 clearly low [7]. VFM, virtual, **no DIC, no noise** [12]: Hill48 within 1.2% with R7 notches, N 26% off with R5; Yld2000-2D within 2% for a steel, α7 13.7% off for an aluminium |
| **Perforated cruciform** [1, 3, 4, 5, 6] | Uniaxial to plane strain at 45° to the arms; some of the first quadrant | 0.14 in the measured area, virtual [4]; 0.2 real [3] | Good. Flat, free edge at the hole | Yes, FEMU: 3.7% with synthetic DIC, 7.1% real [5]. Real Hill48 fit did not predict a 45° tensile test [3]. VFM: identifiability only [1]; on a notched cruciform with a 10 mm hole, Hill48 within 5.7%, exact data [12] |
| **Four-ligament cruciform** [2] | Uniaxial along RD, TD and 45°; biaxial at the joints | Ligaments yield together. Joints yield late and little | Good. Low gradients by design | Yes, FEMU, virtual, DIC included: stresses within 0.3%, r and exponent within 2 to 3%, r_b within 1.7% |
| **Other cut-outs** (several holes, slits set off the axes) | Wider spread than one hole | Off-axis slits: poor hardening, perhaps from load concentrated at the slits [9] | Flat | Yes, second-hand from [9]; no error extracted |

### Other configurations

| Configuration | States and directions | Plastic strain, and what fails first | Plane stress, DIC | Id., error, DIC included? |
|---|---|---|---|---|
| **Arcan** [10] | Shear, tension or mixed, by angle. Shear mode spans uniaxial compression to tension. Nothing equibiaxial | Run to a forming limit in simulation | Good, small area | Yes, VFM, virtual, DIC included: **up to 30% error in the Hill48 parameters**, four starts, four answers. One uniform virtual field only, so it says little about the test |
| **Butterfly and other shear shapes** | Shear to plane strain tension [9] | Not extracted | Good; buckling is the usual concern (*inference*) | See the [uniaxial study](specimen-geometries.md) |
| **Hydraulic bulge** [17] | Equibiaxial at the top, plane strain at the rim, all directions round it | 0.66 at rupture for Al 6022-T43, far beyond any cruciform here | Curved, so stereo DIC; pressure acts on the face, so the virtual work has another term; bending near the rim | VFM on full fields exists for the flow curve [18, not reached]. The shape of this anisotropic bulge hardly depended on the anisotropy, and slip at the draw bead mattered more [17] |
| **Elliptical bulge** | Between plane strain and equibiaxial | As above | As above | No full-field identification found |
| **Out-of-plane (Pottier)**: disc of 130 mm with cut-outs, 15 mm punch [7, 11] | Tension, shear and expansion in one test | Not extracted | Bending and contact; plane stress membrane theory is not enough | Yes, FEMU, real: yield stresses and r right, best ears after the conventional set [7]. DIC through a mirror |
| **Nakajima, Marciniak** | Uniaxial to equibiaxial, one strip width per path | To necking | Contact, friction; Marciniak is flat in the centre | No identification of anisotropy from full fields and force found |
| **Tension-torsion, tube with pressure** | Any ratio at the choice of the user, one state per test | To uniform strain and beyond the slotted cruciform [15] | Needs tubes. Rolled and welded tube is not the sheet as delivered (*inference*) | Homogeneous state; no full-field identification found |
| **Changing load path** on a cruciform [13] | Several states in one test | | As the specimen | Simulated only. The algorithm preferred repeated loading along one axis for its example. Mixes anisotropy with kinematic hardening (*inference*) |

**Two axes on one machine.** A link mechanism in a tensile machine pulls both axes of a cruciform, with load cells in the arms [3, 4]. It is controlled by displacement, so the force ratio follows from the material.

## What is known about identifying anisotropy from a cruciform

**Yld2000-2D**

- *Yield stresses and r-values as unknowns work, `alphas` do not.* With them the fit converged in 3 to 5 iterations; with `alphas` it failed or ended in a local minimum [2, before Table 1]. α1 to α6 are strongly correlated.
- *The perforated cruciform alone does not determine eight `alphas`.* With α7 fixed, α1, α2, α5 and α8 can be found together (largest correlation 0.36); the others should be held [1]. This is an analysis of sensitivities with sensitivity-based VFM. **No parameters were identified and no noise was studied.**
- *Adding a notched test did not lower the error of the `alphas`*: 3.7% alone, 4.7 to 4.9% with it; 7.1% and 12.2% on real tests [5]. The authors blame the model, which cannot follow the change of the work contours.
- *The real notched cruciform fits yield stresses, not r90* [7]. That fit used principal strains along one diagonal line, not the whole field. The VFM study [12] shows the same on virtual data: for an aluminium the r-values are far off between 15 and 60°, for a mild steel they are right.
- *One notched cruciform can determine all eight `alphas` with Swift hardening, on exact data* [12, Table 7]: steel, errors up to 2%, r within 0.05 (*ours*, from the printed parameters). It needs the yield stress along RD tied to the hardening law; without that there are many solutions [12, p. 33]. **For AA6016-T4 the same shape failed** by localisation in the arms [12, Table 6, Fig. 15].

**Hill48**

- The real perforated cruciform gave Hill48 parameters which fit the forces within 0.94%, against 25.7% for Hill48 from r-values. They failed to reproduce tension at 45°, so they hold for that experiment only [3]. This is our finding on notched tests too.
- The fit depends on the number of load steps and on the boundary conditions, and less on DIC settings [4]. VFM needs no displacement boundary conditions, which is a real advantage here (*inference*).

- With VFM on exact data, three cruciforms give hardening within 1%, and F and G within 2.2%. Only N, the shear parameter, separates them: 26, 5.7 and 1.2% [12, Table 4]. The equibiaxial stress is within 0.8% for all three (*ours*, from the printed parameters).

**How cut-outs were designed**

- By hand, for spread of strain: the central hole and the corner fillets. In [12] a hole of 10 mm widened the spread and cut the error in N from 26 to 5.7%. Larger corner notches without a hole did better, 1.2%, because they add states between tension and shear.
- By force balance: ligaments with widths in the ratio 1 to √2/2, so that all yield together [2].
- By rules on strain paths and strain in the centre, or by optimisation of an indicator [9]. As in the uniaxial study, indicators are a weak guide to error.

**Mind the inverse crime.** Errors below 0.5% are published for the perforated cruciform with noise up to 5 µm on the displacements [6]. Data and fit used the same FE model, the material was Hill-type, there was no DIC, and the pull was 0.1 to 0.15 mm.

## What VFM needs with two loaded axes

*Inference throughout, from the principle of virtual work and from reading the code at commit 2837d56.*

**Equilibrium.** Cut the specimen across the four arms. With `P` the first Piola-Kirchhoff stress,

`sum(P_ij G_ij area) = Fx+ ux(right) - Fx- ux(left) + Fy+ uy(top) - Fy- uy(bottom)`

where each virtual displacement is **constant over its cut in the direction of the force, and zero in the other direction**. The first condition removes the unknown distribution of the traction, the second the unknown shear.

**The uniform field is not admissible here.** `ux = x` along the x axis also moves the ends of the y arms sideways, by an amount which varies across the arm. Shear on that cut then does unknown work. It fades with distance from the centre, but it is an error of the field and not of the data. An exact field is easy to make: with `s(x) = x` inside the centre square of half width `l` and constant beyond, and `t(y) = 1` inside `|y| < l`, falling to zero at the ends of the y arms, use `ux = s(x) t(y)`. Its external work is `2 l Fx` if the two x forces are equal. A second field, with x and y exchanged, takes `Fy`. The half width `l` must reach past the fillets into the arms.

**The fields of Martins et al.** [12, eqs. 15 to 17], on one quarter of a symmetric specimen, compared with ours:

| Theirs | Ours | Difference |
|---|---|---|
| `ux = X / W`, takes Fx | `ux = s(x) t(y)` | Theirs moves the cut of the y arm sideways by up to half the unit displacement. Exact only if that cut has no shear, as in their FE if the ends contract freely. Ours is exact for any cut |
| `uy = Y / H`, takes Fy | the same with x and y exchanged | as above |
| `ux = uy = sin(pi X / W) sin(pi Y / H)` | "zero on all four cuts", not specified before | Exact for any cut. The only one with much shear, **so we need it or a like one**. As two fields, one for `ux` and one for `uy`, it gives two equations instead of one |

Three fields leave shear to one equation per step. So their order of the shapes holds for these fields, and not yet for sensitivity-based ones. A quarter model needs RD along an arm; at 45° the whole specimen is needed.

**What is known about the forces.**

- *Four forces measured*: each arm may have its own virtual displacement. Static balance then checks the load cells.
- *One force per axis*: tie the two ends of an axis, or allow only opposite displacements. If the test is symmetric nothing is lost.
- *An arm with unknown force*: hold its virtual displacement at zero.

**Slots and arms outside the region** are harmless if the cut crosses the arm where the whole width is seen. A slotted arm needs either all its strips in view, or a cut inside the slots with an assumption about the traction there.

**A thinned centre** enters through `area`, which already holds the thickness of each point. That is enough for exact plane stress fields. It is wrong near the fillet of the pocket, where stress varies through the thickness, and for a pocket on one side, which bends. DIC on one side sees neither. So a thinned centre costs a solid model and an extra source of error, and buys strain in the centre.

**Sensitivity-based fields** need no new theory. The virtual mesh needs the four ends tied as above. Whether they gain as much as in the notched specimen is open: the only published study [1] stops before identification.

### What would have to change in the code

The brief names `src/data_layouts.rs` (since deleted) as the place of the force. It is not: that file only compared memory layouts. The force lives in `src/models/forces.rs`.

| Place | Now | Needed |
|---|---|---|
| `src/models/forces.rs`, `Force` | One total force per step | One per loaded edge or axis, with its direction |
| `src/models/vfm.rs`, `VirtualGradient` | One virtual displacement per step | One per loaded edge |
| `src/models/gradient.rs`, `uniform_tension` | `G22 = 1 / height` | The two fields `s(x) t(y)` above, and fields which are zero on all cuts |
| `src/fast/identify.rs`, `Problem` and `external_work` | One `force`, external work = force x displacement | Sum over loaded edges. The residual stays one number per field and step |
| `src/fast/prepare.rs` | Maps all four gradient components, takes `area` per point | **Nothing** |
| `src/vfs/mesh.rs`, `free_dofs` | Last row fixed, first row moves as one along y and is fixed in x, sides free | Nodes on the four cuts: one common displacement along the arm, zero across it. Side nodes beside an arm stay free |
| `src/vfs/mesh.rs`, `edge_displacement` | Mean of the first row | One per loaded edge |
| `src/fast/sensitivity.rs`, external work in the update of the fields (line 783) | `force[t] * edge_displacement(u)` | Sum over loaded edges. Moments, projection and scaling stay |
| `src/cli/`, `src/strain/displacement.rs`, `src/io/report.rs` | One `FGlob.csv`, one height, rows trimmed at the loaded ends | A second force file, columns trimmed too |
| `docs/conventions.md` and `tests/conventions.rs` | "Loaded edge" and "free sides" for one axis | Both axes, sign of each force |
| `scripts/fe`: `mesh.py`, `fe.py`, `specimen.py`, `section_force.py` | Rectangular sheet less ellipses, `TOP` pulled along y, one reaction, sections at constant y | Outline with four arms (#46 makes general outlines), node sets for four ends, two pulls with a ratio, two reactions, sections in x and y |

**A first study needs no change in the solver.** `Problem::set_external_work` accepts any external work per field and step. With fixed fields made by hand, both forces can be summed outside. Only sensitivity-based fields need the changes to the mesh and in `sensitivity.rs`.

**Pixels.** A region of 90 mm across 2048 pixels gives 44 µm per pixel, against 16 µm in the 2020 tests. *Inference*: a subset then covers about 2.7 times more of the specimen, and edge bias grows. Exact fields cannot show this; it is the main thing which may undo a gain.

## Shortlist

All in the 1.5 mm sheet. Loads: 30 mm arms carry about 13 kN at 300 MPa.

| | Configuration | Dimensions and source | What it adds to notched tests | Main risk | What would change our mind |
|---|---|---|---|---|---|
| **A** | **Perforated cruciform**, full thickness, cut at 0 and at 45° | Arms 30 mm wide, centre hole Ø20, fillets R10, region 90 x 90 mm. [6] gives the hole, fillets and region and names [5] as origin; the arm width is **scaled by us from Fig. 17 of [6]**. Their thickness is 1.0 mm | Best published record: 3.7% virtual, 7.1% real [5]. Plane strain and some biaxial tension. The ring round the hole pulls at 45° to the arms, so cutting the sheet at 45° moves the best data to RD and TD (*inference*) | States cluster [4]. Ring 15.4 mm wide against arms of 30 mm, so arms stay nearly elastic. Coarse pixels | Drop if the pair 0 + 45° does not beat three notched tests at plane strain and equibiaxial |
| **B** | **Four-ligament cruciform**, full thickness | **Our own**, by the rule of [2], which prints no dimensions: arms 15 mm along RD and TD, square ring of 10.6 mm wide sides at 45°, square hole of 16 mm with R4, outer fillets R8, region about 80 mm | Uniaxial states in three directions in one test, low gradients, so small DIC bias. Stands for "three tensile tests in one" | Joints hardly yield: r_b and exponent weak [2]. Adds little that 0+45+90 notched tests do not have | Drop if equibiaxial error is not below that of three notched tests |
| **C** | **Notched cruciform, thinned centre** | Arms 30 mm, corner notches R5, pocket of 5.65 mm flat radius with fillet 1.5 mm, thinned to half [16, Table 5, for 1.2 mm]. For 1.5 mm: 0.75 mm from both sides | The only one with useful strain near equibiaxial tension | Not plane stress at the pocket fillet. Pocket is small: 11.3 mm across, 257 pixels at 44 µm. Notches still break first | Take it up only if A and B miss the equibiaxial state and a solid model shows an error in force below 0.5% |
| **D** | **Bulge + one notched test at 45°** (the control) | No new shape. In simulation: equibiaxial flow curve with a stated error, beside `yld2000_dn` | Equibiaxial stress directly, at large strain. Real DC04 bulge curves are already here (`data/dc04`) | One state, no direction. r_b needs strain at the top in two directions | If D is as good as A or B, biaxial cruciforms are not worth the work |
| **E** | **Notched cruciform with large corner notches** (Cr3), full thickness | **All in-plane dimensions from [12, Fig. 2c]**: arms 30 mm, notches R7 centred at (15, 15) mm, fillets R2.5, region 60 x 60 mm. No thickness given | The only cruciform with a published VFM identification. States from equibiaxial tension to near shear. Smaller region than A: 29 µm per pixel | Centre has little strain. Largest strain at the notch edge, where DIC is worst. Localises in the 16 mm necks in some materials. RD along the arms leaves 45° weak | Drop if one test is no better than one notched test at 45° |

**What reading [12] changed.** E is new and goes into the first run. A, B and D stay. C stays in reserve, more clearly than before: the published fits recover the equibiaxial stress without much strain there, on exact data with the right model. E's dimensions come from a source; **the arm width of A and all of B are still ours**. The recommendation stays, since [12] has no uniaxial comparison, noise or DIC. On a steel its r-error of 0.05 is about that of *one* notched test here (0.02 to 0.06 at 30, 45 and 60°), with other fields.

**Not taken**: the slotted cruciform (one state, small strain), Arcan (no biaxial tension; notched tests with angles are near it), Nakajima and Marciniak (friction and contact), and tension-torsion (needs tubes). **The Pottier test** did best on real metal, but a punch, contact and bending are outside our plane stress formulation. It is a strong independent check, not a first step.

## What to simulate first

A draft ticket was written with this study. In short:

1. **Check the simulation.** Repeat the Hill48 case of [12] for E: their fields should return their result, about 1% in N. Stop the pull before the maximum force: beyond it plane stress fails [12, p. 32]. Force through sections against reactions, and the residual of the hand-made fields at the truth, below 0.2% of the largest force, as for `yld2000_dn`.
2. **Exact fields, right model** (Yld2000-2D truth of #44). Predicted errors of yield stress and r-value against direction, equibiaxial stress and r_b, at equal noise per point and equal number of points. Sets: A0, A45, A0+A45, B, E, against notched 45, 30+45+60, 0+45+90, and D.
3. **Exact fields, wrong model** (Hill48 on the same truth). Two questions: how wrong is Hill48 outside the region of its test, and does the biaxial force expose the Hill48 set fitted to notched tests?
4. **Exact displacements** at the pixel size each shape would have, through the default fit. Only for a shape which passed.
5. Images only after that.

**Rules, to be fixed before the run** (*proposals*):

- *Go on* if one or two cruciform tests reach a largest error, over yield stress in all directions and equibiaxial, of at most half that of three notched tests; **or** if the Hill48 set from three notched tests misses the cruciform forces by at least 2%, so that its hidden 5% becomes visible.
- *Stop* if neither holds, or if D does as well.
- *Stop after step 4* if the gain is lost to edge bias.

*Expectation*: the first condition fails, since the notched control is already within a few tenths of a percent. The second probably holds. Then the biaxial test earns its place as a **validation** test, and one is enough.

## The case against biaxial

- **Three notched tests already suffice when the model is right**, noise included (above). A richer test cannot improve much on 0.1 to 0.4%.
- **The bulge test gives equibiaxial tension more simply**, and to more strain: 0.66 [17], against 0.14 to 0.2 at best in a perforated cruciform [3, 4], where the biaxial part has less. DC04 bulge curves exist here.
- **Real cruciform results are mixed**: 7 to 12% [5], r90 wrong [7], Hill48 not transferable [3].
- **Which cruciform works depends on the material**: the best shape of [12] failed for an aluminium.
- **Every small error is virtual.** The best virtual results use the same FE model or a mild DIC chain.
- **We cannot test it on real data.** No open data set was found, so a cruciform result would stay a statement about our own FE model.
- **It costs code**: two forces in the solver, the virtual mesh and the FE scripts.
- **What this does not answer**: the bulge test gives one point, no plane strain and no direction. The measured DC04 notched fits are 7 to 9% low in the bulge test ([log](../dc04/log.md)), so the model or the tests are wrong somewhere between uniaxial and equibiaxial tension. Only tests in between can show where. The plane strain states of A are the best reason to do it.

## Open measured data

Found through the search interfaces of Zenodo, figshare, DataCite (which covers Mendeley Data, Dryad and Dataverse) and NIST. Record pages and file lists were read; no large file was downloaded. "Enough" means enough for our chain: fields or images with calibration, forces, thickness.

**No biaxial, cruciform or full-field bulge test of sheet metal with public fields and forces was found.** That is a statement about these searches, not a proof.

| Data | Material, thickness | Contents | Size, licence | Enough for VFM? |
|---|---|---|---|---|
| **NUMISHEET 2025 benchmark**, [10.5281/zenodo.18431261](https://doi.org/10.5281/zenodo.18431261) | DP800HHE; thickness not on the page | Tension in 5 directions, **plane strain in 3, shear in 1**, three repeats each: force and full-field CSV per step. Bulge (7 tests) as text files without fields; layer compression; Nakajima forces; a drawing test for validation. No images | 1.47 GB, CC BY 4.0 | **Probably**, for tension, plane strain and shear. Columns of the exports and the thickness must be checked first. The bulge gives a curve only |
| **vForm-xSteels, KU Leuven**, [10.5281/zenodo.10563072](https://doi.org/10.5281/zenodo.10563072) | DP600 according to [19]; thickness not on the page | Heterogeneous dog-bone at 0, 45, 90°. Rolling direction: 270 stereo pairs, 24 static images for noise, force per image, calibration images and result | 6.24 GB, CC BY 4.0 | **Yes**, once the thickness is known. The best real test of our stereo chain. Uniaxial |
| **vForm-xSteels, Ancona**, [10.5281/zenodo.10563113](https://doi.org/10.5281/zenodo.10563113) | The same steel | Images, forces, displacements, **F** and strain per step | 5.35 GB, CC BY 4.0 | **Yes**, the quickest start: F goes straight into the solver |
| **vForm-xSteels, Aveiro**, [10.5281/zenodo.10563046](https://doi.org/10.5281/zenodo.10563046) | The same steel | Images, displacements, strain | 6.68 GB, CC BY 4.0 | Forces not seen in the files listed |
| **Sandia 304L**, [10.25452/figshare.plus.25483534](https://doi.org/10.25452/figshare.plus.25483534) | 304L, 1.5 mm | Seven shapes, three directions, two rates: images, calibration, forces, drawings | 287 GB, CC0 | **Yes**. Uniaxial. Already named in the [uniaxial study](specimen-geometries.md) |
| **HCT590X and AW-6014**, [10.5281/zenodo.21993433](https://doi.org/10.5281/zenodo.21993433) | 0.8, 1.0, 1.5 mm | Tension at 0, 45, 90° as Aramis projects | 33.9 GB, CC BY-SA 4.0 | Uniaxial, and needs their software |
| **Nakajima AA7075**, [10.5281/zenodo.10731483](https://doi.org/10.5281/zenodo.10731483) | 1.5 mm | Uniaxial and equibiaxial strips | 0.35 GB, no licence given | No: contact and friction, force not found |
| **QP1000**, [10.5281/zenodo.14609769](https://doi.org/10.5281/zenodo.14609769) | QP1000 | Curves from uniaxial, **cruciform** and bulge tests | 0.3 MB, CC BY 4.0 | No fields. Useful to check a yield criterion |
| **Simulated cruciforms**, [10.5281/zenodo.19031432](https://doi.org/10.5281/zenodo.19031432) | Hill48 and CPB06 with Swift | FE results only | 7.33 GB, CC BY 4.0 | Not measured. Could check our FE model |

PMMA and composite cruciforms with images exist, but do not serve metal plasticity.

**Use of these** (*inference*): NUMISHEET 2025 has the states between uniaxial and equibiaxial tension which our DC04 tests lack, on one steel, with a validation test. It does more for the real question than a simulated cruciform.

## Sources

DOIs were checked against Crossref, those of data sets against their repositories.

1. Starman, Zhang, Lava, Halilovič, Coppieters 2024, [10.21741/9781644903131-195](https://doi.org/10.21741/9781644903131-195). Full. [Note](../../docs/literature/starman-2024-vfm-perforated-cruciform.md).
2. Starman, Maček, Halilovič, Lava, Pierron, Coppieters 2026, [10.4028/p-jz5rxd](https://doi.org/10.4028/p-jz5rxd). Full. [Note](../../docs/literature/starman-2026-single-test-cruciform.md).
3. Coppieters, Hakoyama, Debruyne, Takahashi, Kuwabara 2018, real test, [10.3390/icem18-05208](https://doi.org/10.3390/icem18-05208). **Parts, through a tool which summarises pages**: check its numbers before use.
4. The same authors 2018, virtual test, [10.1088/1742-6596/1063/1/012039](https://doi.org/10.1088/1742-6596/1063/1/012039). Full. [Note on 3 and 4](../../docs/literature/coppieters-2018-perforated-cruciform.md).
5. Zhang et al. 2023, [10.1016/j.ijsolstr.2023.112534](https://doi.org/10.1016/j.ijsolstr.2023.112534). Through our [note](../../docs/literature/zhang-2023-multiple-experiments.md).
6. Sharma et al. 2026, [arXiv 2606.17390](https://arxiv.org/abs/2606.17390). Section on the cruciform.
7. Chen, Wang, Chu et al. 2023, [10.3390/ma16216904](https://doi.org/10.3390/ma16216904). Results and conclusions. [Note](../../docs/literature/chen-2023-cruciform-against-out-of-plane.md).
8. The specimen of 7: arms 30 mm, corner notches R5 with centres 34 mm apart, 230 mm long, 2 mm sheet [7, Fig. 6]. After Zhang, Léotoing, Guines, Thuillier 2015, [10.1007/s11340-014-9983-y](https://doi.org/10.1007/s11340-014-9983-y), **not reached**.
9. Two reviews: Rossi et al. 2022, [10.1111/str.12426](https://doi.org/10.1111/str.12426), and Chen, Starman et al. 2024, [10.1007/s11831-024-10200-9](https://doi.org/10.1007/s11831-024-10200-9). Sections on biaxial tests. Second-hand for the papers they describe.
10. Henriques et al. 2023, [10.21741/9781644902479-124](https://doi.org/10.21741/9781644902479-124). Method and results.
11. Pottier et al. 2012, [10.1007/s11340-011-9555-3](https://doi.org/10.1007/s11340-011-9555-3). **Not reached**; described in 7 and 9.
12. Martins, Andrade-Campos, Thuillier 2019, [10.1016/j.ijsolstr.2019.05.019](https://doi.org/10.1016/j.ijsolstr.2019.05.019). Full, with figures. [Note](../../docs/literature/martins-2019-cruciform-vfm.md).
13. Ricciardi, Seidl, Lester, Jones, Jones 2024, [arXiv 2411.07310](https://arxiv.org/abs/2411.07310). Parts.
14. Upadhyay, Panzner, Van Petegem, Van Swygenhoven 2017, [10.1007/s11340-017-0270-6](https://doi.org/10.1007/s11340-017-0270-6). Results on geometry and conclusions. FE only, 316L.
15. Coppieters et al. 2019, [10.1007/s12289-018-1444-1](https://doi.org/10.1007/s12289-018-1444-1). Section on the experiments. The cruciform served below 5% plastic strain, the tube up to uniform strain, about 0.25.
16. Mamros et al. 2022, [10.1016/j.ijmecsci.2022.107663](https://doi.org/10.1016/j.ijmecsci.2022.107663). Sections on design and results.
17. Chen, Scales, Kyriakides 2018, [10.1016/j.ijmecsci.2018.02.002](https://doi.org/10.1016/j.ijmecsci.2018.02.002). **Abstract only.**
18. Rossi, Lattanzi, Barlat, Kim 2022, [10.1016/j.ijsolstr.2022.111532](https://doi.org/10.1016/j.ijsolstr.2022.111532). **Not reached**; named in 9.
19. ESAFORM 2024 paper on the vForm-xSteels database, [10.21741/9781644903131-198](https://doi.org/10.21741/9781644903131-198). Parts.

**Not reached, though relevant**

- Zhang et al. 2014, [10.1016/j.ijmecsci.2014.05.020](https://doi.org/10.1016/j.ijmecsci.2014.05.020): the origin of the notched cruciform, named in 12.
- Two preprints of 2026 on Yld2000-2D from a single heterogeneous biaxial test (SSRN 7412762 and 7661817). They may hold the first real test of design B.
- Maček et al. 2026, [10.4028/p-tf8dpd](https://doi.org/10.4028/p-tf8dpd): a perforated cruciform optimised for identifiability with VFM.
- Schmaltz and Willner 2014, [10.1111/str.12080](https://doi.org/10.1111/str.12080): comparison of biaxial shapes, real tests. Abstract only.
