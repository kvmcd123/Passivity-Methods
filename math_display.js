// Render the TeX as native MathML so the guide works offline without font files.
function renderMathBlocks(container, expressions) {
  container.replaceChildren();
  for (const expression of expressions) {
    const block = document.createElement('div');
    block.className = 'math-display';
    const source = document.createElement('div');
    try {
      source.innerHTML = katex.renderToString(expression, {
        displayMode: true,
        throwOnError: true
      });
      const math = source.querySelector('math');
      if (!math) throw new Error('KaTeX did not produce MathML');
      for (const text of math.querySelectorAll('mtext')) {
        if (text.children.length) text.textContent = text.textContent;
      }
      math.setAttribute('display', 'block');
      block.append(math);
    } catch (error) {
      block.textContent = 'Could not render TeX: ' + expression;
      console.error('Math rendering failed:', expression, error);
    }
    container.append(block);
  }
}
