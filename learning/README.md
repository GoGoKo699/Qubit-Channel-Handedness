# From an unknown direction to an unknown device

The [30 milestones](MILESTONES.md) connect rotation averaging to a laboratory decision. The starting source is Stephen D. Bartlett, Terry Rudolph and Robert W. Spekkens, *Reference frames, superselection rules, and quantum information*, Reviews of Modern Physics 79, 555–609 (2007). The equation numbers here refer to [arXiv v3](https://arxiv.org/pdf/quant-ph/0610030v3), especially Section II.C. [Published review](https://doi.org/10.1103/RevModPhys.79.555)

## Translate three ideas

| In the review | In this experiment |
|---|---|
| Equation (2.14) averages a state under a group action | A Bloch vector with uniformly hidden orientation has zero mean. Length and scalar products can still survive in joint observations. |
| Equations (2.16)–(2.18) average an operation between frame changes | On Bloch coordinates the same rotation acts before and after the linear part, in opposite directions. Our independent-port setting replaces the input rotation by a second independent draw. |
| Theorem 1 separates information lost under averaging from information carried by invariant degrees of freedom | The [degree argument](../science/thresholds.md#degree-counts-calls) looks for the first invariant that actually changes sign under conjugation. It works directly with real channel coordinates. |

In the review the representation acts on Hilbert space. On a spin one half, conjugation by the corresponding unitary rotates the three Pauli coefficients by a proper three-dimensional rotation. A global phase cancels. These are the matrices R and Q in the [experiment](../science/README.md).

## One draw or two

Send the maximally mixed state into the channel twice. In a fixed block both outputs have the same unknown displacement vector. Measure the same uniformly random Pauli axis on each and multiply the two signs. Conditional on the axis the expectation is the squared displacement component. Averaging over the axis gives one third of the squared length. If the frame resets between the two preparations, the two zero means multiply instead. This example explains why an average of tensor powers differs from a tensor power of the average.

The squared length is unchanged by reflection. It detects persistence of the frame, but cannot read handedness. The [receiver](../science/receiver.md) instead constructs products whose mean changes sign.

## One device, two answers

Use the [last diagonal example](../science/thresholds.md#physical-examples) at scale 0.1. With shared axes the columns of the oriented volume cost one, two and three calls. Their mean determinant is 0.000020. In independent frames a vector on the output side must first be carried back to the input coordinates before another forward transformation can act in the same coordinates. A transpose of a **classical matrix estimate** performs that bookkeeping. The columns now cost one, three and five calls and the determinant is 0.000000120.

The numerical values are expectations of particular scores. To obtain a probability, the score must first be bounded and rescaled. To prove that fewer calls cannot work, one must also eliminate **all** lower-degree tests. These steps and the [statistical cost](../science/precision.md) supply the bridge from symmetry to this specific experiment.

## Which system rotates?

Use the state twirl in Eq. (2.14) of the review on a product of three known states. A common rotation leaves their scalar triple product invariant. Now use the operation average in Eqs. (2.16)–(2.18) on three copies of the same device, with a single frame draw. The inverse rotation acts on each of the three inputs before the channel. That extra dependence on the frame changes what survives.

Try the [trine experiment](../science/classical.md#an-attaining-experiment). With the normal along the third axis, take the first readout direction along the first axis. The first probe then points halfway between the second and third axes. Rotate both choices by 120 degrees twice. Each pair of readout axes has dot product −1/2, so the common height of the probes shifts their dot products to 1/4. The sign product detects a signal even though the [averaged chirality](../science/visibility.md#which-signal-survives-averaging) vanishes. The review supplies the averaging rule. The optimum requires an additional comparison of all allowed measurements.
