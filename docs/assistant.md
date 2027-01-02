---
template: assistant.html
description: Copy one prompt to install CONCORD and its skill, verify setup in Python or Seurat and run a local demo or analyze your own cells.
hide:
  - navigation
  - toc
---

# Run CONCORD with AI

<div class="cc-ai-lead">Choose a task and paste one prompt into your coding assistant. It sets up CONCORD and runs the task locally.</div>

<div id="prompts" class="cc-setup">
<section id="setup-options" aria-labelledby="setup-title" hidden>
<h2 id="setup-title"><span>01</span> Choose your task</h2>
<fieldset class="cc-choices" id="dataset">
<legend>What should the assistant do?</legend>
<div>
<label><input type="radio" name="task" value="demo" checked><span>Set up &amp; test</span></label>
<label><input type="radio" name="task" value="pbmc"><span>Try PBMC3k</span></label>
<label><input type="radio" name="task" value="inspect"><span>Inspect my data</span></label>
<label><input type="radio" name="task" value="fit"><span>Analyze my data</span></label>
</div>
</fieldset>
<p id="task-note" aria-live="polite">Fit 512 simulated cells, project 64 more and check the saved model.</p>
<fieldset class="cc-choices">
<legend>Workflow</legend>
<div>
<label><input type="radio" name="workflow" value="python" checked><span>Python / AnnData</span></label>
<label><input type="radio" name="workflow" value="r"><span>R / Seurat</span></label>
</div>
</fieldset>
<label id="scfast-choice" hidden><input id="use-scfast" type="checkbox" autocomplete="off">Use scFAST for preprocessing</label>
<label for="assistant-name">Coding assistant</label>
<select id="assistant-name">
<option value="auto">Auto-detect</option>
<option value="codex">Codex</option>
<option value="claude">Claude Code</option>
<option value="gemini">Gemini CLI</option>
<option value="temp">This session only</option>
</select>
<div id="file-choice" hidden>
<label for="file-path">Local file path <span>Optional</span></label>
<input id="file-path" type="text" autocomplete="off" autocapitalize="off" spellcheck="false" placeholder="cells.h5ad" aria-describedby="path-note">
<small id="path-note">This path appears in the copied or saved prompt. Leave it blank to provide it later.</small>
</div>
</section>
<section class="cc-paste" aria-labelledby="paste-title">
<div class="cc-paste-head">
<h2 id="paste-title"><span>02</span> Paste into your assistant</h2>
<button type="button" data-copy="setup-prompt" aria-live="polite" hidden>Copy prompt</button>
</div>
<div id="setup-prompt" tabindex="0" aria-label="Setup prompt">{{ concord_setup }}</div>
<div class="cc-save"><a id="save-prompt" href="../downloads/concord-prompt.txt" download="concord-prompt.txt">Save prompt ↓</a><a href="../downloads/concord.zip" download>Download skill ↓</a></div>
<div role="status" id="cc-status"></div>
</section>
</div>

Your assistant needs file, terminal and download access. It can see the prompt and command output.

<div class="cc-ai-guide" markdown>

<details id="skill" markdown="1">
<summary>Install the skill manually</summary>

[Download the skill](downloads/concord.zip) · **v1.2** · Updated Jan 1, 2027

1. Verify the ZIP against the SHA-256 in the [setup prompt](#prompts). Extract the entire `concord` folder without overwriting an existing copy.
2. Put it in `.agents/skills/` for Codex or Gemini CLI, or `.claude/skills/` for Claude Code.
3. Ask your assistant to read `concord/SKILL.md` and run the demo.

</details>

<details id="chat" markdown="1">
<summary>Plan an analysis in chat without file access</summary>

<div class="cc-prompts" markdown>

```text
Help me plan a CONCORD analysis using only a non-sensitive summary. Ask about my goal, data format, counts, independent captures and available memory. Suggest a Python or R workflow and explain how to check the results. Do not install software or run a fit.
```

</div>
</details>

[Python guide](quickstart.md) · [Seurat guide](seurat.md) · [Parameter guide](downloads/concord-api.txt){ #parameters } · [API defaults (JSON)](downloads/concord-parameters.json)

</div>
