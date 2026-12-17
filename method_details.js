// All examples use w = u*y - epsilon*u^2/2 - rho*y^2/2.
const linearModel = `Chapter (61)/(62): A = [0 1; -2 -3], B = [0; 1],
C = [1 0], D = 0.5 for (61) and D = 0 for (62).
G(s) = D + 1/(s² + 3s + 2). Fix epsilon = 0.`;
const nonlinearModel = `Van der Pol: ẋ₁ = x₂, ẋ₂ = −x₁ + μ(1−x₁²)x₂ + u,
y = x₂. Unless stated otherwise, μ = 1 and epsilon = 0.`;
const ordinaryResult = `${nonlinearModel}
V = (x₁²+x₂²)/2;  V̇ = u y + (1−x₁²)y².
w − V̇ = (x₁² − 1 − rho/2)y².
rho = −2.5: residual = (x₁²+0.25)y² ≥ 0.
rho = −2: residual = x₁² y² ≥ 0 (tight).
rho = 0: at x=(0,1), residual = −1 (fails).`;
const frequencyResult = `${linearModel}
For (61), P = [3 1; 1 1] certifies rho = 2.
At ω = 0, G(0) = 1, so rho ≤ 2; hence rho* = 2.
For (62), 2 Re G(jω)/|G(jω)|² = 4 − 2ω²:
there is no finite feasible rho with epsilon = 0.`;
const periodicResult = `${linearModel}
Use periodic steady state, u = cos(ωt), over an integer number of cycles.
At ω=1 for (61), G = 0.6−0.3j and 2W/Ey = 8/3.
At ω=2 for (62), G = −0.05−0.15j and 2W/Ey = −4.
Thus these trials require rho ≤ 8/3 and rho ≤ −4 respectively;
they are necessary experimental bounds, not the global indices.`;
const pairResult = `${nonlinearModel}
W = ||xᵃ−xᵇ||²/2. At xᵃ=(2,1), xᵇ=(1,2), Δu=0:
Δy=−1, Δ[(1−x₁²)x₂]=−3 and Ẇ=3.
At rho=−2, w(Δu,Δy)=1, so w−Ẇ=−2.
The ordinary storage certificate does not certify this paired storage.`;
const localStable = `For this stability example set μ=−1 and u=0. Let
P = [1.5 0.5; 0.5 1], S = xᵀPx/2.
On |x₁|≤0.5, Ṡ ≤ −(3/16)||x||².
The sublevel S ≤ λmin(P)/8 stays inside that strip and
converges to the origin. This is a stability result, not a passivity index.`;
const sampleNote = 'The linked scripts run model and residual examples; they are not a general-purpose solver for every optimization or learning method described here.';

const methodDetails = {
 'KYP / LMI': {
  model:'linear',
  equations:`For ẋ=Ax+Bu, y=Cx+Du and V=xᵀPx/2, require P ≻ 0 and
Q = [−AᵀP−PA−rho CᵀC, Cᵀ−PB−rho CᵀD;
     C−BᵀP−rho DᵀC, D+Dᵀ−epsilon I−rho DᵀD] ⪰ 0.
Then 2(w−V̇)=[x;u]ᵀQ[x;u]. Fix rho and maximize epsilon,
or fix epsilon and maximize rho; both are semidefinite programs.`,
  assumptions:'Real continuous-time LTI model; dimensions of u and y agree. P is symmetric. Feasibility is sufficient; a converse requires the appropriate KYP hypotheses. Check eigenvalue tolerances and solver residuals.',
  example:frequencyResult,
  note:sampleNote
 },
 'Frequency-domain inequality': {
  model:'linear',
  equations:`G(s)=C(sI−A)⁻¹B+D. Check for every real ω:
H(ω)=G(jω)+G(jω)*−epsilon I−rho G(jω)*G(jω) ⪰ 0.
For SISO and epsilon=0, rho ≤ infω 2 Re G(jω)/|G(jω)|²,
where G(jω)≠0; separately check zeros, poles, and ω→∞.`,
  assumptions:'A frequency grid alone is not an all-frequency proof. For equivalence to a state-space storage certificate, use the relevant stability, minimality, and boundary-pole conditions; account for initial conditions.',
  example:frequencyResult,
  note:sampleNote
 },
 'Difference-system KYP': {
  model:'linear',
  equations:`Δẋ=AΔx+BΔu,  Δy=CΔx+DΔu.
Use W=ΔxᵀPΔx/2 and the same Q(P,epsilon,rho) as the
ordinary KYP test. Require P ≻ 0 and Q ⪰ 0.`,
  assumptions:'Both trajectories obey the same LTI dynamics and have admissible inputs. W includes nonzero initial differences. The claim is for this difference system.',
  example:`${frequencyResult}\nThe same P and rho=2 certify (61) for every pair of trajectories. For (62), the unbounded frequency ratio precludes a finite rho at epsilon=0.`,
  note:sampleNote
 },
 'Difference-system frequency test': {
  model:'linear',
  equations:`With Δx(0)=0, ΔY(s)=G(s)ΔU(s). Test
G+G*−epsilon I−rho G*G ⪰ 0 for all ω.
The KYP matrix supplies a storage bound when Δx(0)≠0.`,
  assumptions:'Same LTI system for both runs; the zero-initial-difference frequency map alone does not include stored initial energy. An all-frequency conclusion needs the theorem hypotheses.',
  example:`${frequencyResult}\nFor (61), the differential and ordinary transfer maps coincide; the feasible threshold is again rho=2.`,
  note:sampleNote
 },
 'Direct storage or sector bounds': {
  model:'nonlinear',
  equations:`Pick V(x)≥0. Compute R(x,u)=uᵀy−epsilon||u||²/2
−rho||y||²/2−∇V(x)ᵀf(x,u). Require R≥0 for every
admissible (x,u). Integrating gives ΔV≤∫w dt.
For sector bounds, substitute a verified inequality such as
(φ−αz)ᵀ(βz−φ)≥0 to bound R.`,
  assumptions:'The storage is differentiable and nonnegative; all allowed states and inputs must be included. A region-only result applies only while a trajectory stays there.',
  example:ordinaryResult,
  note:sampleNote
 },
 'Subsystem interconnection': {
  model:'nonlinear',
  equations:`For subsystems V̇ᵢ ≤ wᵢ, use V=ΣVᵢ and substitute
the interconnection equations into Σwᵢ. Bound the remaining
external terms by uᵀy−epsilon||u||²/2−rho||y||²/2.`,
  assumptions:'Each subsystem inequality must hold on the same admissible domain. Account for signs at every internal port and do not discard internal power unless it cancels or has a proven bound.',
  example:`${nonlinearModel}
Split V=V₁+V₂ with V₁=x₁²/2, V₂=x₂²/2.
V̇₁=x₁x₂, V̇₂=−x₁x₂+(1−x₁²)y²+uy.
Internal powers cancel. ${ordinaryResult.split('\n').slice(1).join('\n')}`,
  note:sampleNote
 },
 'Regional LMI or polynomial SOS': {
  model:'nonlinear', code:'advanced',
  equations:`For a polynomial region Ω={x:gᵢ(x)≥0}, seek polynomial V and
SOS multipliers sᵢ such that V−Σsᵢgᵢ is SOS and
w−∇Vᵀf−Σtᵢgᵢ is SOS, with sᵢ,tᵢ SOS.
For an affine polytopic matrix Q(θ), a common P with
Q(θᵢ)⪰0 at every vertex certifies the whole polytope.`,
  assumptions:'The polynomial/SOS representation and degree choices determine sufficiency, not necessity. Include the input domain in the multipliers if inputs are bounded; certify that trajectories remain in a claimed region.',
  example:`${nonlinearModel}
At rho=−2, V=(x₁²+x₂²)/2 is SOS and
w−V̇=(x₁x₂)² is SOS globally. At rho=−2.5 it is
(x₁x₂)²+(x₂/2)². At rho=0 the residual is negative
at (0,1), so this V cannot be an SOS certificate.`,
  note:'The code checks the displayed explicit SOS identity; it does not run a general SOS optimizer.'
 },
 'Equilibrium linearization': {
  model:'nonlinear',
  equations:`At f(x̄,ū)=0, define ξ=x−x̄, v=u−ū, z=y−ȳ.
A=∂f/∂x, B=∂f/∂u, C=∂h/∂x, D=∂h/∂u
at the equilibrium. Analyze ξ̇=Aξ+Bv, z=Cξ+Dv using KYP.`,
  assumptions:'The input and output are deviations from their equilibrium values. A linearized certificate does not itself establish a nonlinear neighborhood result; bound the remainder separately.',
  example:`${nonlinearModel}
At (0,0), A=[0 1; −1 1], B=[0;1], C=[0 1], D=0.
With P=I, w−V̇=(−1−rho/2)z².
rho=−2 is tight, rho=−2.5 is feasible, rho=0 fails.
The linearization is unstable even though it has a shortage certificate.`,
  note:sampleNote
 },
 'Classical Zubov PDE': {
  model:'nonlinear', code:'advanced',
  equations:`For autonomous ẋ=f(x), find Z with
∇Z·f = −q(x)(1−Z), Z(0)=0, 0≤Z<1, q(x)>0 away
from the equilibrium. An exact boundary condition Z→1 on the
basin boundary is needed for the full Zubov characterization.
Verify a sublevel set and check indexed passivity separately.`,
  assumptions:'The equilibrium must be asymptotically stable under the stated fixed input. A finite sampled PDE residual is not a basin certificate. Forced trajectories need their own invariance proof.',
  example:`${localStable}
On that set q=−Ṡ>0 away from the origin and Z=1−exp(−S)
satisfies ∇Z·f=−q(1−Z). This is a local PDE solution,
not the full basin or a computed passivity index.`,
  note:'The code evaluates the local Zubov identity; it does not solve a full-domain Zubov PDE.'
 },
 'Passivity storage PDE with PINN': {
  model:'nonlinear', code:'advanced',
  equations:`With Vθ(x)≥0 and Vθ(0)=0, define
Rθ=w(u,h(x,u))−∇Vθ(x)ᵀf(x,u).
For samples (xᵢ,uᵢ), minimize
L(θ)=mean(max(0,−Rθ(xᵢ,uᵢ))²)+positivity penalties.
Search rho with epsilon fixed; verify Rθ≥0 on the entire domain.`,
  assumptions:'Architecture or constraints must enforce normalization and positivity; the input range and state region must be specified. Zero training loss at samples is not a proof, and an unrestricted input requires a global-in-input check.',
  example:`${ordinaryResult}
For a trial network Vθ=θ(x₁²+x₂²)/2 with θ≥0,
θ=1 and rho=−2 give Rθ=x₁²x₂². Thus the loss is
zero on every sample, and the explicit identity verifies this
particular candidate globally; no training convergence is implied.`,
  note:'The code trains one neuron on two samples and checks the exact candidate. It is not a general PINN solver.'
 },
 'Incremental gradient descent': {
  model:'nonlinear', code:'incremental_gradient', pythonOnly:true,
  modelDefinitions:'For this scalar example, x is the state, u the input, y the output and t the time. Superscripts a and b identify two trajectories that start from the same state.',
  equations:'Use the equations above to compute an adjoint gradient along the perturbed trajectory.',
  assumptions:'The two initial states must match and the paired storage must be nonnegative and vanish on the diagonal. The output difference must have nonzero energy. Both trajectories must remain in the claimed domain. The adjoint requires Jacobians along the perturbed trajectory; a reversed input on the nominal system is not generally the adjoint for a time-varying Jacobian. A finite search gives a trial bound, not a certificate or a globally optimal index.',
  example:`The scalar system and sinusoidal nominal input are specified above.
The coefficient norm is fixed at 0.8. Starting from the displayed
initial coefficients, 80 projected descent steps improve the
necessary bound on rho from approximately 0.93644 to −1.28192.
The iteration stops at its limit; convergence is not claimed.
The code also checks forward and reverse Jacobian propagation.`,
  note:'The Python example performs a finite-amplitude paired search, checks the reverse Jacobian, and reports the optimizer stop reason. It does not implement a general incremental-passivity solver.'
 },
 'Two-trajectory storage': {
  model:'nonlinear',
  equations:`Let Δu=uᵃ−uᵇ, Δy=yᵃ−yᵇ. Choose W(xᵃ,xᵇ)≥0,
W(x,x)=0, and require
∂ₐW f(xᵃ,uᵃ)+∂ᵦW f(xᵇ,uᵇ)
≤ ΔuᵀΔy−epsilon||Δu||²/2−rho||Δy||²/2.`,
  assumptions:'Both states and inputs must range over the claimed paired domain. A counterexample rejects the selected W, not necessarily every possible storage.',
  example:pairResult,
  note:sampleNote
 },
 'Jacobian and differential metric': {
  model:'nonlinear',
  equations:`δẋ=A(x,u)δx+B(x,u)δu; δy=C(x,u)δx+D(x,u)δu.
For Vδ=δxᵀM(x)δx/2, use
V̇δ=δxᵀ(MA+AᵀM+Ṁ)δx/2+δxᵀMBδu.
Require w(δu,δy)−V̇δ≥0 for all tangent signals and
operating points; Ṁ=Σ(∂M/∂xᵢ)fᵢ.`,
  assumptions:'Uniform differential bounds do not automatically lift to finite differences: state-path, common-input-path, metric, and supply conditions must also hold. A frozen Jacobian is not the full nonlinear system.',
  example:`${nonlinearModel}
J=[0 1; −1−2x₁x₂, 1−x₁²], M=I.
At x=(1,1), δx=(1,−1), δu=0, V̇δ=2.
At rho=−2, w=1 and the residual is −1. No finite rho
works for this M at this point when all δx are allowed.`,
  note:sampleNote
 },
 'Incremental Zubov PDE': {
  model:'nonlinear', code:'advanced',
  equations:`On paired dynamics F=(f(xᵃ,u),f(xᵇ,u)) with common input,
seek Z(xᵃ,xᵇ) with Z=0 on the diagonal and
∇Z·F=−q(xᵃ,xᵇ)(1−Z), q>0 off the diagonal.
Verify an invariant paired sublevel and then check the
separate inequality Ẇ≤w(Δu,Δy).`,
  assumptions:'The diagonal is invariant only with matching dynamics and compatible inputs (e.g. common u). State boundedness and attraction to a noncompact diagonal must be handled; this PDE is not an incremental passivity inequality.',
  example:`For μ=−1, common u=0, and both states in the ball ||x||≤1/4,
let δ=xᵃ−xᵇ, W=δᵀPδ/2, P=[1.5 0.5;0.5 1].
The mean-value Jacobian bound gives Ẇ≤−0.34||δ||².
On an invariant paired subset, Z=1−exp(−W) solves the
local PDE with q=−Ẇ. No incremental index is implied.`,
  note:'The code evaluates the paired local PDE identity; it does not solve a full incremental Zubov PDE.'
 },
 'Lifted passivity PDE with PINN': {
  model:'nonlinear', code:'advanced',
  equations:`Parameterize Wθ(xᵃ,xᵇ)≥0 and Wθ(x,x)=0. Minimize
mean(max(0, Ẇθ−w(Δu,Δy))²) on sampled pairs and inputs.
Use automatic differentiation for Ẇθ and independently
verify the residual over the complete paired domain.`,
  assumptions:'A finite sample and diagonal constraint do not prove an inequality between samples. If the example candidate fails, the whole neural network class has not been ruled out.',
  example:`${pairResult}
The simple candidate Wθ=θ||xᵃ−xᵇ||²/2 at θ=1 has
positive squared hinge loss 4 at that sample for rho=−2;
the example is a rejected candidate, not a trained certificate.`,
  note:'The code checks a paired quadratic candidate; it does not train a PINN.'
 },
 'Integral supply test': {
  model:'linear',
  equations:`W=∫uᵀy dt, Eu=∫||u||²dt, Ey=∫||y||²dt.
For V(x(0))=0 or V(x(T))=V(x(0)), any valid pair obeys
epsilon Eu+rho Ey≤2W. With Ey>0 and epsilon=0,
rho≤2W/Ey. Include explicit integration and sensor error.`,
  assumptions:'A repeated input is not enough: initial storage must be zero or the full state must return to the same value. Otherwise include the unknown storage change. Time synchronization matters.',
  example:periodicResult,
  note:sampleNote
 },
 'Stochastic input sampling': {
  model:'linear',
  equations:`Draw inputs uₖ from a stated distribution, run reset or
state-cycle trials, and compute bₖ=(2Wₖ−epsilon Eu,ₖ)/Ey,ₖ.
For Ey,ₖ>0, the intersection is rho≤minₖ bₖ.
Use separate test trials to estimate violation frequency.`,
  assumptions:'Specify the distribution, bandwidth, amplitude, duration and resets. Independent samples are needed for distribution-specific uncertainty estimates. Unobserved trials can always give stronger bounds.',
  example:`${periodicResult}
These two deterministic trials illustrate how a sampled set
generates bounds; a random experiment requires drawing
the inputs and reporting its seed and sampling distribution.`,
  note:sampleNote
 },
 'Gradient descent on inputs': {
  model:'linear',
  equations:`Parameterize u=u(t;θ), enforce the chosen input constraints,
and with Ey>0 minimize b(θ)=(2W−epsilon Eu)/Ey for rho
at fixed epsilon. For epsilon instead at fixed rho, minimize
(2W−rho Ey)/Eu with Eu>0. Differentiate through the
simulation or use finite differences; replay the final input.`,
  assumptions:'Use zero-storage starts or closed state cycles and specify signal constraints. A local optimizer and finite horizon give an upper bound from the found experiment, not necessarily the global index.',
  example:`${linearModel}
For sinusoidal steady-state trials of (62), b(ω)=4−2ω².
At ω=1, b=2; at ω=2, b=−4, an improving search direction.
As ω→∞ it tends to −∞; no finite rho exists at epsilon=0.`,
  note:'The code checks representative input/frequency trials; it does not claim global convergence of gradient descent.'
 },
 'Paired input-output experiments': {
  model:'linear',
  equations:`From synchronized trials form Δu and Δy, then
WΔ=∫ΔuᵀΔy dt, EuΔ=∫||Δu||²dt, EyΔ=∫||Δy||²dt.
With zero initial paired storage or a closed paired state
cycle, epsilon EuΔ+rho EyΔ≤2WΔ.`,
  assumptions:'The initial states must match for a diagonal-zero paired storage, or the paired state must return to its initial value. Include time alignment and measurement errors.',
  example:`${periodicResult}
Take run b as the zero trajectory and run a in periodic
steady state; the paired state returns to its starting point.
The bounds apply to these pairs, not all possible inputs.`,
  note:sampleNote
 },
 'Small perturbation experiments': {
  model:'linear',
  equations:`For a baseline u and perturbed input u+h v, compute
δyₕ=(yₕ−y)/h. Repeat for decreasing h and compare δyₕ.
Apply the paired integral test to Δu=h v and Δy=h δyₕ;
the bound is unchanged by the common scale h.`,
  assumptions:'Reset to matched initial conditions or use verified paired state cycles. Measurement noise grows relative to h; observed convergence does not prove a uniform differential inequality.',
  example:`${linearModel}
For (61) the system is exactly linear: δyₕ is independent
of h. A periodic perturbation v=cos(t) gives rho≤8/3,
an experimental bound rather than the true rho*=2.`,
  note:sampleNote
 },
 'Fit storage from segments': {
  model:'linear',
  equations:`Choose Vₚ=xᵀPx/2, P⪰0. For every measured segment,
trace(P(x_bx_bᵀ−x_ax_aᵀ))/2 ≤
∫[uᵀy−epsilon||u||²/2−rho||y||²/2]dt.
Fit P subject to these inequalities, allowing measured errors.`,
  assumptions:'State data are required and should cover the region of interest. Fit feasibility is not a domain-wide certificate unless the model or a justified uncertainty bound verifies it.',
  example:`${linearModel}
For (61), P=[3 1;1 1], rho=2 satisfies every exact
segment inequality because its full KYP residual is positive
semidefinite. A finite set of segments alone would not prove it.`,
  note:'The code evaluates the displayed candidate; it does not solve a storage-fitting optimization.'
 },
 'Identify a model and error set': {
  model:'linear',
  equations:`Fit ẋ≈Ax+Bu and y≈Cx+Du from data, then construct an
uncertainty set U with justified coverage. Require
Q(P,epsilon,rho; A,B,C,D)⪰0 for every member of U.
For a polytopic affine Q, check every vertex with common P.`,
  assumptions:'Prediction accuracy alone does not establish a uniform error set. Account for derivative estimation, noise, excitation, unmodeled dynamics and the domain where the set is valid.',
  example:`${linearModel}
As a no-uncertainty sanity check, let U contain exactly the
known matrices of (61). P=[3 1;1 1] certifies rho=2.
The singleton is justified only because this is a known model;
real identification needs a nontrivial validated error set.`,
  note:'The code uses the known chapter models as a sanity check; it does not build a data-driven uncertainty set.'
 },
 'Fit storage on state pairs': {
  model:'nonlinear',
  equations:`Fit Wₚ=(xᵃ−xᵇ)ᵀP(xᵃ−xᵇ)/2, P⪰0, from paired segments:
Wₚ(t_b)−Wₚ(t_a)≤∫w(Δu,Δy)dt.
The diagonal condition is built into this parameterization.`,
  assumptions:'Use synchronized state pairs and quantify noise. A finite-segment fit is a candidate; verify the continuous paired inequality separately.',
  example:`${pairResult}
Even if a dataset happened to fit P=I at rho=−2, this
unseen paired point would invalidate that candidate.`,
  note:'The code evaluates a paired candidate; it does not solve a storage-fitting optimization.'
 },
 'Estimate local Jacobians': {
  model:'nonlinear',
  equations:`Near (x̄,ū), fit Δẋ≈AΔx+BΔu and Δy≈CΔx+DΔu
using independent perturbations and least squares. Compare
predictions on held-out perturbations, then apply KYP to the
identified local model.`,
  assumptions:'Perturbations must excite all fitted directions; report step size, noise, operating point and fit errors. A local fit is not a uniform-domain certificate.',
  example:`${nonlinearModel}
At (0,0), the exact Jacobian is A=[0 1;−1 1], B=[0;1].
With C=[0 1], D=0 and P=I, rho=−2 is tight for
the local model; finite-difference estimates approach A as h→0.`,
  note:'The code uses the analytically known Jacobian as a reference; local-data fitting requires measured perturbations.'
 },
 'Bound Jacobian uncertainty': {
  model:'nonlinear',
  equations:`Enclose (A,B,C,D) in a justified set U on the operating
region. Require the differential KYP inequality for all
members of U, including Ṁ for a variable metric.
For affine polytopes and common constant M, check vertices.`,
  assumptions:'The enclosure must cover all admissible points and inputs, not merely sampled Jacobians. A differential result becomes incremental only with appropriate path and supply conditions.',
  example:`${nonlinearModel}
At x=(1,1), J=[0 1;−3 0]. For M=I and δx=(1,−1),
δu=0, V̇δ=2 whereas w at rho=−2 is 1. Therefore any
valid uncertainty set containing this J fails for M=I;
this does not rule out a different metric.`,
  note:'The code checks a specific Jacobian and metric; it does not construct an uncertainty enclosure.'
 }
};
