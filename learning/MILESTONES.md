# A route through the handedness experiment

The first twelve milestones assemble the experimental model, from one spin to joint observations under a hidden rotation. The next eighteen build the operational argument from a single slot to the worst-case cost of repeated blocks. See the [source bridge](README.md) for the review and notation.

## Background and preliminaries

### M01 One spin

**Central question.** What can one Pauli measurement reveal?

**Understanding target.** Read a Bloch component as an expectation that can be estimated from repeated signs.

**Prerequisites.** None.

**Conceptual connection.** Turns coordinates into measurable quantities.

**Source.** [Experiment](../science/README.md#the-experiment)

### M02 Affine action

**Central question.** What happens to opposite input spins?

**Understanding target.** Recover the center by averaging two output vectors and the response by taking their half difference.

**Prerequisites.** M01.

**Conceptual connection.** Separates translation from contraction.

**Source.** [Experiment](../science/README.md#the-experiment)

### M03 Physicality

**Central question.** Which parameters describe an allowed process?

**Understanding target.** Recognize the normalized Choi matrix, the transposed input Pauli basis and the fixed input marginal.

**Prerequisites.** M01, M02.

**Conceptual connection.** Provides a test for physical examples.

**Source.** [Examples and Choi proof](../science/thresholds.md#physical-examples)

### M04 Conjugation

**Central question.** Which Pauli component changes under a mirror?

**Understanding target.** Conjugate the input and output, and use conjugated Kraus operators to explain why the resulting channel is physical.

**Prerequisites.** M02.

**Conceptual connection.** Defines the alternative without supplying a physical transpose operation.

**Source.** [Experiment](../science/README.md#the-experiment)

### M05 Rotations

**Central question.** Can a proper rotation reverse handedness?

**Understanding target.** Factor the mirror into a proper common rotation and a displacement reversal.

**Prerequisites.** M04.

**Conceptual connection.** Gives a convenient representative of the mirror orbit.

**Source.** [Experiment](../science/README.md#the-experiment)

### M06 Two ports

**Central question.** When can a direction on the output side be used at the input?

**Understanding target.** Track the left and right rotations in the linear part of a channel.

**Prerequisites.** M02, M05.

**Conceptual connection.** Distinguishes the two frame conventions.

**Source.** [Review II.C and notation](README.md#translate-three-ideas)

### M07 Averaging operations

**Central question.** What survives one hidden draw?

**Understanding target.** Translate the review’s channel twirl into a prediction for the mean displacement and mean linear part.

**Prerequisites.** M05, M06.

**Conceptual connection.** Connects frame ignorance with averaged observables.

**Source.** [Review II.C and notation](README.md#translate-three-ideas)

### M08 Repeating a shot

**Central question.** Why does holding the axes fixed matter?

**Understanding target.** Compare the product of two Pauli outcomes on fresh outputs under one draw and under two independent draws.

**Prerequisites.** M01, M07.

**Conceptual connection.** Identifies an observable correlation that is still blind to sign.

**Source.** [Two draws](README.md#one-draw-or-two)

### M09 Volume

**Central question.** Can three vectors with the same pair overlaps have opposite orientations?

**Understanding target.** Evaluate a determinant under a proper rotation, a reflection and a simultaneous reversal of its three columns.

**Prerequisites.** M05, M08.

**Conceptual connection.** Introduces an observable sensitive to handedness.

**Source.** [Worked volumes](README.md#one-device-two-answers)

### M10 Orbit geometry

**Central question.** When are the alternatives statistically identical?

**Understanding target.** Explain why zero orbit distance implies the same distribution of frames applied to either template.

**Prerequisites.** M05, M06, M07.

**Conceptual connection.** Shows why different calibrated channels may be indistinguishable.

**Source.** [Experiment](../science/README.md#the-experiment)

### M11 Access

**Central question.** What can the laboratory carry across blocks?

**Understanding target.** Trace ordinary channel calls and persistent memory through a reset. Identify the unavailable frame labels and dilation.

**Prerequisites.** M03, M08, M10.

**Conceptual connection.** Specifies the class of strategies covered by the converse.

**Source.** [Experiment](../science/README.md#the-experiment)

### M12 The full decision

**Central question.** How should the cost of learning one sign be measured?

**Understanding target.** State the known template, fixed sign, resampling, charged slots and two success criteria.

**Prerequisites.** M08, M09, M10, M11.

**Conceptual connection.** Assembles the operational question from the local experiment.

**Source.** [Two questions](../science/README.md#two-operational-questions)

## Narrative and innovation

### M13 Degree and calls

**Central question.** How does a call enter a decision probability?

**Understanding target.** Expand unnormalized adaptive branches in the system Pauli basis with memory operators as coefficients.

**Prerequisites.** M02, M11, M12.

**Conceptual connection.** Bounds the degree in one block.

**Source.** [Degree criterion](../science/thresholds.md#degree-counts-calls)

### M14 Invisible information

**Central question.** Can memory join short blocks into a longer observation?

**Understanding target.** Average each block tensor and show why equality survives every contraction of products of those tensors.

**Prerequisites.** M08, M13.

**Conceptual connection.** Promotes one-block blindness to an unrestricted converse.

**Source.** [Degree criterion](../science/thresholds.md#degree-counts-calls)

### M15 Sparse estimates

**Central question.** Why randomize the input sign?

**Understanding target.** Use the sign-weighted and ordinary mean outcomes to recover matrix and displacement coordinates.

**Prerequisites.** M01, M02, M13.

**Conceptual connection.** Supplies an unbiased one-call score.

**Source.** [Pauli probes](../science/receiver.md)

### M16 Products

**Central question.** Which estimates can be multiplied?

**Understanding target.** Allocate distinct slots to all factors, including repeated coordinate labels. Explain why separate summands can reuse the same data.

**Prerequisites.** M08, M15.

**Conceptual connection.** Constructs a polynomial response without quantum memory.

**Source.** [Pauli probes](../science/receiver.md)

### M17 A binary answer

**Central question.** How can a weak signed mean beat guessing?

**Understanding target.** Choose a global bound on the random score, normalize it and randomize the final bit.

**Prerequisites.** M14, M16.

**Conceptual connection.** Proves both directions of the degree criterion.

**Source.** [Binary answer](../science/receiver.md#turning-the-score-into-one-bit)

### M18 The output Gram matrix

**Central question.** Why do independent axes cost extra factors?

**Understanding target.** Cancel the input rotation by multiplying the matrix by its transpose. Count the calls for the three resulting vectors.

**Prerequisites.** M06, M09, M16.

**Conceptual connection.** Connects the nine-call statistic with a two-qubit state invariant.

**Source.** [Independent axes](../science/thresholds.md#independent-axes)

### M19 Singular directions

**Central question.** Why does a singular-value collision hide the sign?

**Understanding target.** Construct matching half-turns at both ports, including a repeated zero singular value.

**Prerequisites.** M10, M18.

**Conceptual connection.** Identifies all zeros of the determinant with physical symmetries.

**Source.** [Independent axes](../science/thresholds.md#independent-axes)

### M20 Excluding eight calls

**Central question.** How can all possible better polynomials be excluded?

**Understanding target.** Use the nine distinct zero hyperplanes of a signed diagonal representative and polynomial divisibility.

**Prerequisites.** M14, M17, M19.

**Conceptual connection.** Turns an available invariant into a sharp query bound.

**Source.** [Independent axes](../science/thresholds.md#independent-axes)

### M21 The skew vector

**Central question.** What extra information do common axes preserve?

**Understanding target.** Decompose the matrix into symmetric and skew parts. Track the axial vector under proper rotations.

**Prerequisites.** M05, M06, M09.

**Conceptual connection.** Identifies three lower-degree tests unavailable under independent rotations.

**Source.** [Shared axes](../science/thresholds.md#shared-axes)

### M22 Low orders

**Central question.** Why can four calls be necessary?

**Understanding target.** Classify odd terms through degree three by diagonal half-turns and signed permutations.

**Prerequisites.** M13, M21.

**Conceptual connection.** Distinguishes two scalar alignments from an oriented three-vector test.

**Source.** [Shared axes](../science/thresholds.md#shared-axes)

### M23 Residual symmetry

**Central question.** What if all three low-order tests vanish?

**Understanding target.** Find the symmetry axis when the skew part is nonzero and derive the six factors in the symmetric case.

**Prerequisites.** M19, M20, M22.

**Conceptual connection.** Excludes five as a first informative length.

**Source.** [Shared axes](../science/thresholds.md#shared-axes)

### M24 Noisy examples

**Central question.** Can entanglement-breaking devices retain a handedness?

**Understanding target.** Use the product-basis Choi decomposition. Compare both determinants on one physical map. For the three-call row, compare equal probes with the tilted trine. Explain why a first measurement can reach the classical optimum while a sufficiently reliable qubit does better.

**Prerequisites.** M03, M18, M23.

**Conceptual connection.** Shows how the frame convention changes the threshold at fixed channel.

**Source.** [Examples and Choi proof](../science/thresholds.md#physical-examples) · [Probe geometry](README.md#which-system-rotates) · [First-gap comparison](../science/visibility.md)

### M25 Stable separation

**Central question.** Why must a well-separated template have a nonzero signal of controlled size?

**Understanding target.** Relate a perturbation to a zero component or repeated spectral value to the orbit-distance promise.

**Prerequisites.** M10, M19, M23.

**Conceptual connection.** Derives quantitative bounds from the geometry of symmetries.

**Source.** [Fixed blocks](../science/precision.md#a-guaranteed-signal-for-fixed-blocks)

### M26 Near symmetry

**Central question.** What if the skew part is small but nonzero?

**Understanding target.** Compare discarding the skew part with turning about its axis. Bound the latter mismatch by the three witnesses.

**Prerequisites.** M21, M25.

**Conceptual connection.** Extends the fixed-window cost to all shared-frame channels.

**Source.** [Fixed blocks](../science/precision.md#a-guaranteed-signal-for-fixed-blocks)

### M27 Long blocks

**Central question.** How does averaging groups improve the estimate?

**Understanding target.** Explain why minimal degree forces harmonicity and how a zero-free ball controls the derivatives of the score.

**Prerequisites.** M16, M20, M23, M25.

**Conceptual connection.** Establishes uniform variance control in the two determinant settings.

**Source.** [Long blocks](../science/precision.md#more-slots-in-the-same-frame)

### M28 Giving away information

**Central question.** Why can classical labels bound adaptive quantum tests?

**Understanding target.** Represent the hard channel by a positive mixture of fixed operations. Simulate the complete experiment given those labels.

**Prerequisites.** M11, M14, M24.

**Conceptual connection.** Reduces the lower bound to classical statistical discrimination.

**Source.** [Statistical converse](../science/precision.md#why-a-quantum-memory-cannot-improve-the-worst-case-order)

### M29 Likelihoods

**Central question.** Why does the exponent double?

**Understanding target.** Expand a likelihood into orthogonal subsets of slots. Identify the first unmatched terms and combine independent blocks using the density floor.

**Prerequisites.** M14, M28.

**Conceptual connection.** Relates the degree obstruction to reliable discrimination.

**Source.** [Statistical converse](../science/precision.md#why-a-quantum-memory-cannot-improve-the-worst-case-order)

### M30 The full comparison

**Central question.** What is the cost of changing the calibration schedule?

**Understanding target.** Separate equal orbits, first advantage and constant-confidence testing. State which growing-block bounds apply to which channels.

**Prerequisites.** M17, M20, M23, M24, M26, M27, M29.

**Conceptual connection.** Unites the operational protocol, impossibility result and statistical cost.

**Source.** [Two questions](../science/README.md#two-operational-questions)
