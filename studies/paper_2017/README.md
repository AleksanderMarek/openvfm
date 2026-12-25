# Why does the 2017 paper rank the virtual fields differently?

In 2017 the author of this project and coauthors published a paper on sensitivity-based virtual fields. It compared several types of virtual fields on simulated data with noise. Our solver gave a different ranking. This page tells why. The [log](log.md) has all numbers and commands. It is written for agents.

## In short

- **The scale of the cost function explains the different ranking.** The paper and our solver used different settings for it.
- **We can reproduce the published results**, but only with a certain fault in the stress calculation.
- **This fault is our conclusion, not an observation.** We do not have the program of 2017.

## The question

The virtual fields method finds material parameters from measured strain and force. A virtual field decides how much each point counts. We compare three types:

- **The uniform virtual field**: each point counts in proportion to its volume.
- **Total sensitivity-based virtual fields (total SBVFs)**: a point counts more if its stress reacts strongly to a parameter.
- **Incremental SBVFs**: they use the change of this reaction within one load step.

In the paper, incremental SBVFs were the best choice when the strain contained noise. In our own study with noise, they were the worst. The choice of the virtual fields matters for every user of the method, so we had to know which answer is right.

## What we did

We simulated the specimen of the paper again and added noise of the same size to the strain. We then repeated the identifications of the paper with 25 to 100 load steps. The material had linear hardening, so there were two parameters: the yield stress Y0 and the hardening modulus H.

## What we found

**The scale decides the ranking.** With SBVFs, each parameter has its own virtual field. The cost function divides the terms of each virtual field by a scale, so that they can be compared. This scale is the average of the largest values, and the user of the program chooses how many values enter. The paper used the largest 15% and our solver 30%.

With 15%, incremental SBVFs are better than the uniform virtual field in the test of the paper. With 30%, they are worse. The probable reason is that the virtual field for Y0 has large values in a few load steps only. If the average contains more steps than these, the scale becomes too small. The noise of all other steps then receives too much weight.

Total SBVFs hardly react to this setting. With the correct stress calculation, they were always better than the uniform virtual field in this study.

**The errors at high noise need another explanation.** With 100 load steps, the paper found H = 0 with the uniform virtual field. Our solver finds 92% of the true H for the same case. We could reproduce the published values only with a deliberate fault. Noise can make a yielding point look elastic for one load step. In the faulty version, such a point loses all its plastic strain. The calculated values of H then differ from those of the paper by about 1% of the true value or less.

## What is not proven

- **The fault is inferred.** The MATLAB file which we have contains a line which prevents exactly this fault. The comment beside this line names the case. This supports our conclusion, but it does not prove it.
- **We interpreted two unclear points of the paper**: how the noise was added to the shear strain, and how the 15% was counted.
- **Both tests used simple noise and linear hardening.** Smaller shares than 30% were better in both. This was not enough evidence to change the default of 30%.

## What this means today

Total SBVFs are our default choice. Incremental SBVFs depend on a setting for which we have no physical argument.

One question to the author of this project is open: did the stress calculation of 2017 lose the plastic strain during false elastic steps?
