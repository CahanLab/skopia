# Save a Panels figure: implementation plan

> Executed inline (Patrick asked for no check-ins, 2026-11-30); one fresh
> reviewer on the whole branch at the end.

**Goal:** Panels figures save as `embedding_panels` records in
`uns['skopia_figures']`, list in the Figures tab, and reopen in Panels as drawn.

**Architecture:** a new figure kind on the existing Figures machinery
(adaptor + routes + codegen), a pure frontend serializer, and Save / Open
wiring in `FigureBuilder` and `FiguresView`.

**Spec:** `docs/superpowers/specs/2026-11-30-save-panels-figure-design.md`

## Global constraints

- Tests first (pytest for the adaptor and routes, vitest for the pure module).
- Backend tests: `"<main repo>/.pixi/envs/pyscn/bin/python" -m pytest -q -p no:warnings` from the worktree's `backend/`.
- Frontend: `npx tsc --noEmit` and `npx vitest run` from the worktree's `frontend/`.
- Every record step needs its codegen entry (`test_codegen` fails otherwise).
- No edits in the main checkout (his `--reload` backend is serving real data).

## Review focus

1. A crop saved, then cells deleted (same embedding): open must refuse, not draw shifted cells. (Task 1 test `..._refuses_a_crop_after_cells_change`.)
2. An embedding deleted or re-made with fewer dims: `figure_data` 409s. (Task 1.)
3. A figure saved with UCell / log1p / a layer, reopened after Display changed: panels score with the saved settings. (Task 2 round-trip test, browser check.)
4. A cellset overlay over 42k cells: the record step does not inline 42k indices. (Task 1 `..._caps_long_index_lists_in_the_record`.)
5. Save, delete the record in the Figures tab, Save again: creates a new record rather than 404ing. (Task 3, browser check.)

---

### Task 1: backend kind

**Files:** `backend/skopia/adaptor.py`, `backend/skopia/config.yaml`,
`backend/skopia/api/routes.py` (`FigureUpdateRequest.inputs`),
`backend/skopia/codegen.py` (`figure_update` passes `inputs`),
test `backend/tests/test_panels_figure.py`.

**Produces:** `create_figure('embedding_panels', inputs={embedding, dim_x, dim_y, cell_indices}, params={...})`;
`update_figure(id, title=, params=, inputs=)`; `figure_data(id)` →
`{figure_id, kind, embedding, dim_x, dim_y, n_cells, rows, cols, panels: [{title, color_mode, source}], n_overlay, note}`.

Tests:
- `test_create_records_inputs_with_the_cell_count_and_defaults` — `inputs['n_cells'] == adata.n_obs`; params filled from config (`rows == 2`, `panels == []` when not given… but a create must pass `rows*cols` panels, so the test passes four).
- `test_params_are_checked` — rows 0 or 4, panels length ≠ rows*cols, unknown colorMode, non-hex background → ValueError.
- `test_update_can_change_inputs_only_for_panels` — new `cell_indices` accepted for `embedding_panels`; `inputs` on a barplot → ValueError.
- `test_figure_data_summarises_and_notes_missing_columns` — a metadata panel on a deleted column appears in `note`.
- `test_figure_data_refuses_a_crop_after_cells_change` and `..._missing_embedding_or_dim` → `FigureInputMissing`.
- `test_all_cells_figure_survives_a_cell_count_change` (`cell_indices: null`).
- `test_caps_long_index_lists_in_the_record` — inputs and cellset overlay over `SELECTION_CAP` are counts in the logged step, full in the stored record.
- `test_codegen_replays_create_and_update_with_inputs` — replay against a fresh adaptor reproduces the record's inputs and params.
- Route: `PATCH /api/figures/{id}` with `inputs` round-trips.

### Task 2: frontend record module

**Files:** create `frontend/src/lib/panelsFigureRecord.ts` + test;
`lib/figures.ts` (kind + label); `lib/figureSchemas.ts` (`embedding_panels: []`) + its test.

**Produces:**
- `type ScoringSnapshot = { expressionTransform, clipPercentile, geneSetScoringMethod, geneSetPerGeneNorm, geneSetPerGeneClip, geneSetAggregation, layer: string }`
- `scoringSnapshot(prefs: DisplayPreferences, layer: string): ScoringSnapshot`
- `effectiveScoring(figure, prefs, layer): { prefs: DisplayPreferences; layer: string }`
- `figureToRecord(fig: Figure, liveScoring: ScoringSnapshot, nCells: number): { title: string; inputs: Record<string, unknown>; params: Record<string, unknown> }`
- `figureSignature(fig: Figure, liveScoring: ScoringSnapshot, nCells: number): string`
- `panelsFromRecord(params): Omit<FigurePanel,'id'>[]`, `overlaySpecs(params)`.

Tests: round trip of panels and layout; a cellset mask ↔ indices; `allCells` → `cell_indices: null`; panning (sharedZoom) leaves the signature unchanged, a recolour changes it; a figure with `scoring` saves that snapshot, not the live one.

### Task 3: store + Panels Save

**Files:** `store.ts` (Figure fields `savedId`, `savedSignature`, `allCells`, `scoring`; `createFigure` sets them; `cropFigure(…, allCells?)`; `markFigureSaved`; `openFigure(fig: Figure)`), `FigurePanel.tsx` (score with `effectiveScoring`), `useData.ts` (overlay rescoring helper uses the figure's scoring), `FigureBuilder.tsx` (Save button + status, *Use Display's settings*, confirm on *New figure*), `App.tsx` (`beforeunload` while unsaved). Store tests in `store.test.ts`.

### Task 4: Figures tab open

**Files:** `FiguresView.tsx` (summary renderer + *Open in Panels*), `lib/panelsFigureRecord.ts` `buildFigureFromRecord(record, coords, n_cells, slot, datasetKey)` + test.

### Task 5: docs, review, merge, release

CHANGELOG under `[Unreleased]`, CLAUDE.md Panels paragraph, ROADMAP entry removed, whole-branch review, merge `--no-ff`, `pixi run release 0.7.0` (features since v0.6.0 → minor), push branch and tag.
