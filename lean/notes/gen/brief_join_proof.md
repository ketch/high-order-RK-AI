# Brief: RKGen round 3, phase 2: proofs of the joining lemmas

Rules: `lean/notes/gen/COMMON.md`. Read `GENERAL_PLAN.md` §7–8, `STATE.md` (round 3), `join_blueprint.md` (your plan),
`lean/RKGen/Join.lean`. Frozen: every existing statement in `lean/RKGen/*.lean`, in particular `gL_rescale`, `gL_join`,
`gL_join_ordinary`, `gL_linear_joined` as written. If a statement is false or unprovable as written, stop and report
(the supervisor must ask the realization supervisor before any change). New lemmas go in new files.

## Parts

| part | proves | files you own | prefix |
|---|---|---|---|
| joinA | `gL_rescale`, `gL_join` (with the shared construction `gJ_core` of the blueprint and its closed-form lemmas for η that part joinB will use; state those lemmas early and tell the supervisor their signatures) | `lean/RKGen/JoinCore.lean` (new; split if long) and the two proof bodies in `Join.lean` | `gJ_` |
| joinB | `gL_join_ordinary`, `gL_linear_joined` (the algebraic ORDINARY argument of the blueprint, **only after the supervisor confirms the independent check of it**), and the lemma ⟨t^m (1−t)^d⟩ ≠ 0 | `lean/RKGen/JoinOrdinary.lean` (new) and the two proof bodies in `Join.lean` | `gK_` |

`Join.lean` is shared: each part edits only its own two proof bodies, and may add one import line at the top. When a
lemma is proved, remove the line "**Not proved** (deferred, …)" from its docstring (and, when all four are proved, the
supervisor updates the module docstring). Use `Endpoint.lean`'s reflection lemmas where the blueprint says so.

## Process

Your workstation copy and cores are in your prompt (this team may use CPUs 0–15 only). rsync the current `lean/RKGen/`
tree into your copy first. `check.sh` only. At the end: no `sorry` in your proofs, `#print axioms` of your public
theorems (say which `sorryAx` come from the other part), scratch files deleted, final message under 250 words. Report a
gap at once (SendMessage to "main").
