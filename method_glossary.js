// Definitions supplement the equations and worked examples in each dialog.
const commonDefinitions = {
  linear: 'In these examples, x is the two-component state, u is the scalar input, y is the scalar output, and t is time. A, B, C and D are the state, input, output and feedthrough matrices in ẋ=Ax+Bu, y=Cx+Du. G(s) is the input–output transfer function, s is its complex argument, j²=−1, and ω is angular frequency.',
  nonlinear: 'Here x=(x₁,x₂) is the state, u is the input, y is the output and t is time. f is the state dynamics, h is the output map, and μ is the Van der Pol parameter. The example specifies μ and any fixed input when they differ from μ=1.'
};

const methodDefinitions = {
  'KYP / LMI': 'P is a symmetric storage matrix, V is stored energy, Q is the residual matrix, and I is the identity matrix. Superscript T denotes transpose; ≻ and ⪰ mean positive definite and positive semidefinite.',
  'Frequency-domain inequality': 'I is the identity matrix; * denotes conjugate transpose, Re the real part, and SISO a single-input, single-output system. ρ* is the greatest feasible output index at ε=0.',
  'Difference-system KYP': 'Δx, Δu and Δy are differences between two trajectories of the same model. P is a symmetric storage matrix, W is the difference storage, and Q is the KYP residual matrix.',
  'Difference-system frequency test': 'Δx, Δu and Δy are differences of two trajectories; ΔU and ΔY are their Laplace transforms. P is a storage matrix, W is difference storage, Q is the KYP matrix, and * is conjugate transpose.',
  'Direct storage or sector bounds': 'V is a nonnegative storage, ∇V its state gradient, R the supply minus its derivative, T the final time, and φ(z) a nonlinearity bounded by sector slopes α and β.',
  'Subsystem interconnection': 'Vᵢ and wᵢ are the storage and supply of subsystem i; V is their total storage. V₁ and V₂ are the two example storages.',
  'Regional LMI or polynomial SOS': 'Ω is the region defined by inequalities gᵢ≥0; V is storage, and sᵢ and tᵢ are nonnegative sum-of-squares (SOS) multipliers. θ is an uncertain parameter, θᵢ its vertices, λᵢ nonnegative weights summing to one, and Q the matrix to check.',
  'Equilibrium linearization': 'x̄ and ū are equilibrium state and input, ȳ is the corresponding output; ξ, v and z are their deviations. A, B, C and D are the indicated Jacobians evaluated at equilibrium, P is a storage matrix and I is identity.',
  'Classical Zubov PDE': 'Z is a basin function, q is a positive rate, S is a candidate Lyapunov function, and P is its symmetric matrix. λmin(P) is its smallest eigenvalue; ∇ is the state gradient and a dot means a time derivative.',
  'Passivity storage PDE with PINN': 'Vθ is a storage candidate parameterized by θ; Rθ is its dissipation residual, L is a training loss, and i indexes state–input samples. ∇ denotes the state gradient.',
  'Incremental gradient descent': 'Δu and Δy are input and output differences, T is the horizon, E is output-difference energy, and r is the trial quotient. Aᵦ, Bᵦ, Cᵦ and Dᵦ are Jacobians along the perturbed trajectory b; v, δx and δy are input, state and output variations. p is the backward adjoint, w its forcing and Tᵦ* its input–output adjoint. ζ is the reverse-time state variation and s=T−t. The basis functions φᵢ parameterize Δu, c contains their coefficients, R is their fixed norm, g is the quotient gradient and α is a line-search step.',
  'Two-trajectory storage': 'Superscripts a and b identify two trajectories; Δu and Δy are their input and output differences. W is a storage for the pair; ∂aW and ∂bW are its gradients with respect to the first and second state.',
  'Jacobian and differential metric': 'δx, δu and δy are infinitesimal state, input and output variations. A, B, C and D are Jacobians along the nominal trajectory, M is a state-dependent metric, Vδ is differential storage, and I is identity.',
  'Incremental Zubov PDE': 'Superscripts a and b label two states, F is their combined vector field under common input, δ is their state difference, W is a paired Lyapunov function, Z is the associated basin function, and q is its positive decay rate.',
  'Lifted passivity PDE with PINN': 'Superscripts a and b label two trajectories; Δu and Δy are their differences. Wθ is a paired storage candidate, θ its parameter, L a sampled loss, and i the sample index.',
  'Integral supply test': 'T is the trial duration; 𝒲 is integrated input–output power, and Eᵤ and Eᵧ are input and output energies. V is storage and ρ* is the greatest feasible output index at ε=0.',
  'Stochastic input sampling': 'k indexes trials, 𝒲ₖ is integrated input–output power, Eᵤ,ₖ and Eᵧ,ₖ are input and output energies, and bₖ is the resulting trial bound.',
  'Gradient descent on inputs': 'θ parameterizes the trial input, 𝒲 is integrated input–output power, Eᵤ and Eᵧ are input and output energies, and b is the trial bound being minimized.',
  'Paired input-output experiments': 'Superscripts a and b identify two experiments; Δu and Δy are their differences. 𝒲Δ is integrated difference power, and EᵤΔ and EᵧΔ are difference-signal energies.',
  'Small perturbation experiments': 'h is the perturbation amplitude, v is the perturbation input, y is the baseline output, yₕ is the perturbed output, and δyₕ is their scaled difference. Δu and Δy are the actual signal differences.',
  'Fit storage from segments': 'P is a symmetric storage matrix, Vₚ is its quadratic storage, xₐ and xᵦ are measured states at times tₐ and tᵦ, tr is matrix trace, and Q is the KYP residual matrix.',
  'Identify a model and error set': 'A, B, C and D are model matrices; 𝒰 is their uncertainty set. P is a common storage matrix, Q the KYP matrix, θᵢ the uncertainty vertices, and λᵢ their nonnegative weights summing to one.',
  'Fit storage on state pairs': 'Superscripts a and b label trajectories, P is a symmetric storage matrix, Wₚ is the paired storage, and tₐ and tᵦ are the segment endpoints. Δu and Δy are input and output differences.',
  'Estimate local Jacobians': 'x̄ and ū denote the operating point; Δx, Δu and Δy are small deviations. A, B, C and D are the corresponding state and output Jacobians, P is a storage matrix, and I is identity.',
  'Bound Jacobian uncertainty': '𝒰 encloses the Jacobians A, B, C and D; δx, δu and δy are variations, M is a differential metric, Vδ is its storage, and J is the state Jacobian at the example point.'
};

const methodInstructions = {
  'KYP / LMI': 'Substitute the state and output equations into the supply and storage derivative. Fix either index and optimize the other over a symmetric positive-definite storage matrix; check the resulting residual matrix and solver tolerances.',
  'Frequency-domain inequality': 'Form the transfer response and check the matrix inequality at every frequency. In the scalar case the displayed ratio bounds the output index; zeros, poles and the high-frequency limit need separate checks.',
  'Difference-system KYP': 'Subtract the two state and output equations. Apply the same matrix inequality to the resulting difference model and use the quadratic difference storage.',
  'Difference-system frequency test': 'With matching initial states, analyze the transfer map from input differences to output differences. For nonzero initial differences use the state-space storage inequality instead.',
  'Direct storage or sector bounds': 'Choose a nonnegative storage, differentiate it along the dynamics, and prove that the residual is nonnegative over all admissible states and inputs. A verified sector inequality can supply a bound on a nonlinearity.',
  'Subsystem interconnection': 'Sum the individual subsystem storage inequalities, substitute the interconnection equations, and bound the combined external supply. Retain all internal terms until their cancellation or bounds are established.',
  'Regional LMI or polynomial SOS': 'Choose the region, storage degree and nonnegative polynomial multipliers. Alternatively, for an affine polytopic residual, check every vertex using the same storage matrix.',
  'Equilibrium linearization': 'Shift state, input and output to deviations from equilibrium, compute all four Jacobians there, and apply a linear storage or frequency test to the resulting local model.',
  'Classical Zubov PDE': 'For the fixed-input autonomous dynamics, solve or approximate the displayed equation and verify the boundary conditions and an invariant sublevel. The resulting stability domain must be followed by a separate passivity check.',
  'Passivity storage PDE with PINN': 'Choose a normalized nonnegative storage architecture, minimize the sample residual loss, and then verify the storage and dissipation inequalities over the entire stated state–input domain.',
  'Incremental gradient descent': 'Run a matched-start pair and integrate the difference signals. Form the Jacobian on the perturbed trajectory, solve its adjoint backward for the coefficient gradient, and apply a projected descent step with backtracking. The reverse-flow Jacobian transports state variations backward but is not the adjoint. Replay the final pair and report only a trial bound.',
  'Two-trajectory storage': 'Differentiate the paired storage along both copies of the system and compare it with the difference-signal supply for every admissible pair of states and inputs.',
  'Jacobian and differential metric': 'Form the variational dynamics along the nominal trajectory, including the derivative of a state-dependent metric. Verify the differential inequality uniformly, then check the additional conditions for lifting it to finite differences.',
  'Incremental Zubov PDE': 'Use two copies of the system with a common input, verify invariance of the diagonal and a paired sublevel, and check the incremental supply inequality separately.',
  'Lifted passivity PDE with PINN': 'Construct a nonnegative paired storage that vanishes on the diagonal, minimize the sampled hinge loss and independently verify the residual across the paired domain.',
  'Integral supply test': 'Integrate input–output power and signal energies over each valid trial. Intersect the resulting necessary inequalities, accounting for the storage change and measurement errors.',
  'Stochastic input sampling': 'Draw trials from a specified input distribution, compute a bound from each valid reset or state-cycle trial, and report independent validation separately from the training samples.',
  'Gradient descent on inputs': 'Choose a constrained input parameterization and minimize the appropriate trial quotient with one index fixed. Verify the final trial by replay; a local optimizer need not find the global bound.',
  'Paired input-output experiments': 'Synchronize the two trajectories, form their input and output differences and integrate the paired supply. Require matched initial states or a verified closed paired state cycle.',
  'Small perturbation experiments': 'Compare baseline and perturbed outputs for decreasing perturbation amplitudes, then apply the paired integral test to the actual differences. Report the nominal trajectory and measurement noise.',
  'Fit storage from segments': 'Fit a positive-semidefinite quadratic storage matrix against the measured segment inequalities. Verify the resulting candidate beyond the observed segments.',
  'Identify a model and error set': 'Fit the state-space model, construct a justified uncertainty set, and verify a common storage inequality throughout it. Vertex checks apply only when the relevant residual is affine over the polytope.',
  'Fit storage on state pairs': 'Fit a positive-semidefinite quadratic storage to paired segments. The diagonal condition is built into this parameterization; check the continuous paired inequality separately.',
  'Estimate local Jacobians': 'Fit local state and output changes using independent perturbation directions. Validate the fit on held-out perturbations before analyzing the fitted linear model.',
  'Bound Jacobian uncertainty': 'Enclose all state and port Jacobians over the operating domain and test a differential storage inequality uniformly, including the metric derivative where applicable.'
};
