const plotCatalog = {
  linear: {
    src: 'plots/linear_frequency.png',
    alt: 'Linear systems (61) and (62): index boundaries and frequency-grid convergence.',
    caption: 'Linear examples: the left panel is the Pareto boundary of the frequency inequality, computed from stationary points and endpoint limits. The right panel shows error of nested frequency-grid estimates against that boundary; a finite grid is not a proof.'
  },
  nonlinear: {
    src: 'plots/vanderpol_storage.png',
    alt: 'Van der Pol: residual versus rho, sample trajectory, and quadratic-storage feasible region.',
    caption: 'Van der Pol, μ = 1: the shaded region and maximal pair apply to the stated quadratic storage. The sample trajectory illustrates, but does not prove, the inequality. The maximal pair is (ε, ρ) = (0, −2), not a tradeoff curve.'
  },
  pinn: {
    src: 'plots/pinn_convergence.png',
    alt: 'One-parameter PINN-style candidate: parameter and sampled residual loss over gradient iterations.',
    caption: 'PINN-style example: gradient descent fits one parameter to two residual samples. The loss converges on those samples only; the separate analytic identity is what verifies this particular candidate.'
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

for (const plot of Object.values(plotCatalog)) {
  document.querySelector('#plot-gallery').append(makePlot(plot));
}

const nonlinearPlotMethods = new Set([
  'Direct storage or sector bounds',
  'Subsystem interconnection',
  'Regional LMI or polynomial SOS'
]);
function showMethodPlot(title, model) {
  const target = document.querySelector('#method-plot');
  target.replaceChildren();
  if (model === 'linear' || nonlinearPlotMethods.has(title) ||
      title === 'Passivity storage PDE with PINN') {
    const heading = document.createElement('h3');
    heading.textContent = 'Illustration';
    const key = title === 'Passivity storage PDE with PINN' ? 'pinn' : model;
    const plot = makePlot(plotCatalog[key], 'method-plot');
    const note = document.createElement('p');
    note.className = 'note';
    note.textContent = 'The figure shows the shared model example, not a separate run of every method.';
    const code = document.createElement('p');
    code.className = 'code-links';
    for (const [label, href] of [['Python plot code', 'plot_examples.py'], ['MATLAB plot code', 'plot_examples.m']]) {
      const link = document.createElement('a');
      link.href = href;
      link.textContent = label;
      code.append(link);
    }
    target.append(heading, plot, note, code);
  }
}
