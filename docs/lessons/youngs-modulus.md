# A wrong E moves the hardening, and DIC data do not show which E is right

**Lesson.** On `full_data` with large deformation, 200500 instead of 205000 MPa (2.2%) moves H by 33 MPa with the uniform field, 11 with total fields and 136 with incremental ones. The fit to DIC data does not tell which value is right: the residual was lowest between 201400 and 202800, and H came closer to the truth with the wrong E, probably because two errors cancel. The displacements of the FE model settled it: 200500 leaves 65 N², 205000 leaves 38967.

**When it holds**

- An error of about 1% in strain, area or force shifts the balance of the elastic steps like an error in E. So identify E separately, from elastic images or unloading.
- In the demonstrator, a force 5% too high raises the flow curve by 4.9 to 6.4% and not evenly by 5%, because E is held.
- One dataset, one material.

**Older tables**: those with E = 205000 on the image datasets, to compare with the 2020 reports, contain this error. It partly cancels that of smoothing.

**Records**: [which E fits `full_data`](../agents/records/sensitivity-fields.md#which-e-fits-full_data), [the FE model has E = 200500](../agents/records/displacements-from-images.md#the-fe-model-behind-the-images-has-e--200500), [demonstrator](../agents/records/demonstrator.md)
