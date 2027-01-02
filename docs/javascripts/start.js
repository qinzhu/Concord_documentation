(() => {
  const byId = id => document.getElementById(id);
  const options = document.querySelectorAll("[data-option]");
  const status = byId("cc-status");

  function showPath(key) {
    options.forEach(option => {
      const selected = option.dataset.option === key;
      option.setAttribute("aria-pressed", String(selected));
      byId(option.dataset.option).hidden = !selected;
    });
    status.textContent = "";
  }
  options.forEach(option => option.addEventListener("click", () => showPath(option.dataset.option)));
  document.querySelectorAll("[data-route]").forEach(link => {
    link.addEventListener("click", () => showPath(link.dataset.route));
  });
  if (options.length) showPath("terminal");

  document.querySelectorAll("[data-copy]").forEach(button => {
    button.hidden = false;
    const title = button.textContent;
    let timer;
    button.addEventListener("click", async () => {
      const code = byId(button.dataset.copy);
      try {
        await navigator.clipboard.writeText(code.textContent.trim());
        button.textContent = "Copied ✓";
        status.textContent = "";
        clearTimeout(timer);
        timer = setTimeout(() => { button.textContent = title; }, 2100);
      } catch {
        const range = document.createRange();
        range.selectNodeContents(code);
        const selection = window.getSelection();
        selection.removeAllRanges();
        selection.addRange(range);
        status.textContent = "Text selected. Press Ctrl+C or ⌘C to copy.";
      }
    });
  });
})();
