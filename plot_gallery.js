const plotCatalog = {
  linear: {
    src: 'plots/linear_frequency.png',
    alt: 'Linear systems (61) and (62): index boundaries and frequency-grid convergence.',
    caption: 'Linear examples: the left panel is the Pareto boundary of the frequency inequality, computed from stationary points and endpoint limits. The right panel shows error of nested frequency-grid estimates against that boundary; a finite grid is not a proof.'
  },
  sampled: {
    src: 'plots/sampled_pareto.png',
    alt: 'Sampled-input and continuous-frequency Pareto boundaries for both linear examples.',
    caption: 'Frequency-domain boundary versus an optimized finite sampled-input quotient. The sampled estimate uses 2,500 samples at 0.01 s with first-order-hold inputs and zero initial state, like the chapter. It optimizes the finite sampled quadratic form by an eigenvalue calculation, not the chapter’s gradient algorithm; discretization and finite horizon prevent it from being a certificate.'
  },
  linearTime: {
    src: 'plots/linear_time.png',
    alt: 'System (61): sinusoidal input and output, storage change and accumulated supply.',
    caption: 'Time-domain simulation of system (61), with x(0)=0, u=sin(t), ε=0, ρ=2 and V=xᵀPx/2 for P=[[3,1],[1,1]]. The integrated inequality is illustrated along this trajectory only.'
  },
  nonlinear: {
    src: 'plots/vanderpol_storage.png',
    alt: 'Van der Pol: residual versus rho, sample trajectory, and quadratic-storage feasible region.',
    caption: 'Van der Pol, μ = 1: the shaded region and maximal pair apply to the stated quadratic storage. The sample trajectory illustrates, but does not prove, the inequality. The maximal pair is (ε, ρ) = (0, −2), not a tradeoff curve.'
  },
  nonlinearTime: {
    src: 'plots/nonlinear_time.png',
    alt: 'Forced Van der Pol input, output, storage change and accumulated supply.',
    caption: 'Time-domain simulation with μ=1, x(0)=(0,1), u=0.2 sin(t), ε=0, ρ=−2 and V=(x₁²+x₂²)/2. This trajectory illustrates the separately verified storage inequality.'
  },
  incrementalGradient: {
    src: 'plots/incremental_gradient.png',
    alt: 'Incremental gradient descent trial bound and final paired inputs and outputs.',
    caption: 'Finite-amplitude matched-start pairs for ẋ=x−x³+u, y=x, over 0–4 s. The search uses four cosine coefficients with fixed norm 0.8 and stops after 80 steps. The trial bound is necessary if an incremental storage exists; it is not a global index or certificate.'
  },
  pinn: {
    src: 'plots/pinn_convergence.png',
    alt: 'One-parameter PINN-style candidate: parameter and sampled residual loss over gradient iterations.',
    caption: 'PINN-style example: gradient descent fits one parameter to two residual samples. The loss converges on those samples only; the separate analytic identity is what verifies this particular candidate.'
  },
  hjb: {
    src: 'plots/hjb_time.png',
    alt: 'Discounted LQR value along closed-loop trajectories and finite-horizon Riccati entries.',
    caption: 'Left: discounted HJB feedback can be stable or unstable for the undiscounted plant. Right: finite-horizon passivity-shortage Riccati matrix for the explicitly stated example; the two panels solve different problems.'
  },
  nonlinearHjb: {
    src: 'plots/nonlinear_hjb_time.png',
    alt: 'Nonlinear HJB feedback, value function and accumulated cost over time.',
    caption: 'Exact nonlinear HJB example with x(0)=1.5 and u=−2x. The value plus accumulated cost remains equal to its initial value; the algebraic HJB identity holds globally.'
  }
};

function makePlot(plot, className) {
  const figure = document.createElement('figure');
  if (className) figure.className = className;
  const link = document.createElement('a');
  link.href = plot.src;
  const image = document.createElement('img');
  image.src = plot.src;
  image.alt = plot.alt;
  image.loading = 'lazy';
  link.append(image);
  const caption = document.createElement('figcaption');
  caption.textContent = plot.caption;
  figure.append(link, caption);
  return figure;
}

for (const [key, plot] of Object.entries(plotCatalog)) {
  const target = key === 'hjb' || key === 'nonlinearHjb' ? '#hjb-figures' : '#plot-gallery';
  document.querySelector(target).append(makePlot(plot));
}

const nonlinearPlotMethods = new Set([
  'Direct storage or sector bounds',
  'Subsystem interconnection',
  'Regional LMI or polynomial SOS'
]);
function showMethodPlot(title, model) {
  const target = document.querySelector('#method-plot');
  target.replaceChildren();
  if (model === 'linear' || nonlinearPlotMethods.has(title) || title === 'Incremental gradient descent' ||
      title === 'Passivity storage PDE with PINN') {
    const keys = model === 'linear' ? [['Frequency-domain results', 'sampled'], ['Time-domain results', 'linearTime']] :
      title === 'Incremental gradient descent' ? [['Gradient search and paired trajectories', 'incrementalGradient']] :
      title === 'Passivity storage PDE with PINN' ? [['Training illustration', 'pinn']] :
      [['Storage certificate', 'nonlinear'], ['Time-domain results', 'nonlinearTime']];
    for (const [label, key] of keys) {
      const heading = document.createElement('h3');
      heading.textContent = label;
      target.append(heading, makePlot(plotCatalog[key], 'method-plot'));
    }
    const note = document.createElement('p');
    note.className = 'note';
    note.textContent = title === 'Incremental gradient descent' ?
      'These results are for the paired nonlinear example above.' :
      'These figures illustrate the shared model, not a separate run of every method.';
    const code = document.createElement('p');
    code.className = 'code-links';
    for (const [label, href] of [['Python plot code', 'plot_examples.py']]) {
      const link = document.createElement('a');
      link.href = href;
      link.textContent = label;
      code.append(link);
    }
    target.append(note, code);
  }
}
