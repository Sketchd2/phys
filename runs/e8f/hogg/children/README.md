# The brief the eight time-saving sessions share (2026-12-26)

You are one of eight sessions working at the same time on one aim: water's whole goal in `runs/e8f/hogg/GOAL.md` in under 8 hours on the owner's PC (8 worker threads, about 5 GB free, an RTX 2060 through wgpu and Vulkan, Windows). The owner asked for these sessions, for time optimisation. Repository: phys, branch `claude/e8f-orchestrator` (checked out).

READ FIRST: CLAUDE.md (all of it: the axioms, whose decision it is, the traps), GOAL.md, the last four sections of `runs/e8f/hogg/cheaper.md` (what a box costs now, part by part), and `runs/e8f/hogg/forces-time.md`.

WHERE A BOX'S TIME GOES (8 waters, 0.954 g/cm3, vdW-DF2, `gpu/examples/box_on_card.rs`, 825 s on the PC): set-up and first density 130 s (electrostatics' tables 47, nuclear attraction 31, exchange-correlation grid 10); 17 to 19 coarse steps at about 10.7 s (Coulomb 3.4, exchange-correlation 3.2, matrices 4.0); 3 visits to the full grids (Coulomb about 25 s each, exchange-correlation 37 of which dispersion 22); forces 300 s (grid electrostatics 196, exchange-correlation 61, one-electron 42). The PC is some 2 to 3 times slower than your container for most parts.

TO MEASURE HERE: `cargo build --release --example surface_box --example force_time`. `TOL=1e-7 PHYS_PROFILE=1 target/release/examples/surface_box runs/e8f/hogg/surface/hundred/rest.txt OUTDIR partner/df2 w37` solves that box and prints each part's seconds. For the forces alone: `PHYS_PROFILE=1 target/release/examples/force_time runs/e8f/hogg/surface/pilot/boxes.txt train00 STATEFILE REFERENCEFILE` solves once, stores the density, then only times the forces and compares them with the reference (it writes the reference on first use: do that BEFORE you change anything). Your container has 4 cores and no graphics card: wgpu runs on the software renderer (llvmpipe), so card code can be checked for correctness here but not timed; estimate its time and say it is an estimate.

RULES
- Accuracy is not yours to trade. Energies must agree with the code before you to 1e-8 Ha (or better, say what) and forces to 1e-7 Ha/bohr, unless your task below says otherwise. Anything that would change an answer by more is a proposal with numbers, switched OFF by default, for the owner to decide.
- Nothing fitted or chosen by hand for water; the engine must serve any substance. No new dependencies in the core crate. Card code goes in `gpu/`.
- Measure before asserting a cause. Verify each new test against a planted defect. Keep doc comments saying why, in the style of the file.
- Do not edit docs/PLAY.md, docs/PHYSICS.md, src/chem/analyse.rs, CLAUDE.md or `runs/pc/`. Stay in the files your task owns; if you must touch another, make the smallest change and say so in the report.
- Nothing deferred silently: what you found and did not do goes in the report.
- Slow commands: split independent parts and run them together, without overloading 4 cores. Run the tests that cover what you changed in release (`cargo test --release --test linear --test box_coulomb --test vdw --test box_vdw`, `linear_slow`, `electrons` for the relevant names; `cd gpu && cargo test --release` if you touch it), and `cargo check --target wasm32-unknown-unknown --lib` (rustup target add wasm32-unknown-unknown if missing).
- Do not start further sessions or agents. No pull requests. No scheduled tasks. Do not send anything outside the repository.
- Commit small, each with its measurement in the message, no model names anywhere. Push ONLY to your own branch, named below, after every finished step, so that nothing is lost if you stop.
- FINISH with a report file `runs/e8f/hogg/children/NAME.md` on your branch: a table of before and after in seconds (same machine, same box, alone), what was wrong, what was tried and did not help, how the answers compare, what is left with its worth. Then stop. Time limit: about 6 hours of work; push what you have by then.
- If a question comes up that the plan does not answer (a law, an accuracy trade, an interface), write it in the report and carry on with the rest.

## Who owns what

| name, branch `claude/e8f-orchestrator-NAME` | part | files |
|---|---|---|
| card-images | the sums over atoms' images, on the card | new `gpu/src/images.rs` and its shader; the seam in `src/electrons/linear/box_coulomb.rs` (`near_images`, `short_potential`, the image block of `gradient`) |
| grid-shares | shares of space, functions on the grid, the rest of the electrostatic forces | `src/electrons/linear/periodic.rs`, `values::over_points`, `box_coulomb.rs`'s `batch_fields`, `pull` and the Poisson-grid half of `gradient` |
| fewer-steps | how many steps and visits a solve takes, and where it starts | `src/electrons/linear/mod.rs`, `src/electrons/linear/scf.rs` or wherever the mixing is, the starting density |
| dispersion | the non-local visit and its forces | `src/electrons/vdw.rs`, `src/electrons/linear/box_vdw.rs`, `gpu/src/lib.rs`, `rows.wgsl`, `own.wgsl` |
| exchange-correlation | its matrix, its density, its forces | `src/electrons/linear/xc.rs`, `src/electrons/gradient.rs` |
| one-electron | nuclear attraction and overlap at set-up, their forces, the electrostatics' tables at set-up | `box_coulomb.rs` from `reciprocal_vectors` down and `new`, `src/electrons/integrals.rs` |
| matrices | purification, products, the inverse factor | `src/electrons/linalg.rs`, `src/electrons/linear/purify.rs`, `inverse.rs`, `gpu/src/product.rs`, `gemm.wgsl` |
| simulation | what the simulation on the learned surface costs | new files in `runs/e8f/hogg/simulation/` |
