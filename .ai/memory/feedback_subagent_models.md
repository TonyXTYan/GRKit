---
name: feedback-subagent-models
description: Run subagents on Sonnet or Opus, not on the newest model, to spare its weekly allowance
date: 2026-11-17
---
Tony, 17 Nov 2026, during the alpha 4.1 build (a session that was running about nine subagents at once on the newest model): "note: weekly fable usage is getting used up like crazy, please consider --model sonnet or opus for future subagents".

What I did from then on (my reading of it, not his words): builders and fixers run on Opus, reviewers on Sonnet, play-testers on Haiku and Sonnet as he already asked on 11 Nov; the newest model is kept for the lead. In a workflow script that is `model: 'opus'` or `model: 'sonnet'` in each `agent()` call's options; with the Agent tool it is the `model` parameter.

He said "please consider", so it is a strong preference rather than a rule: if a job plainly needs the newest model, say so and ask.

**22 Nov 2026, on resuming alpha 4.1:** "please also balance sonnet/opus subagents with varying thinking efforts." Done in `prototypes/alpha-4-1/notes/workflows/stage-b.js`: heavy work builds and fixes on Opus at high effort; light work builds on Sonnet at high effort and fixes on Sonnet at medium; reviewers run on Sonnet at high effort for heavy work and medium for light. Choose the effort per job: low for mechanical stages, high only where the work is hard to get right.
