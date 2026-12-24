# The graphics card, for the session on the PC

Work only in the worktree `E:\Projects\phys-beads`. Leave `E:\Projects\phys`
and its untracked files alone, edit no source, open no pull request, and stop
no program you did not start.

What this is: every iteration of a solve makes one or two large matrices of
potentials. `gpu/src/matrix.rs` makes their *changes* on the card in single
precision and the processor does the rest. It has been checked only on a
software driver; the times on the real card are what is wanted.

1. In `E:\Projects\phys-beads`: `git fetch origin claude/e8f-orchestrator`, then
   `git switch -c claude/card-pc FETCH_HEAD`. This file being there is the check
   that it is the right commit. `overnight.log` may stay where it is.
2. `cd gpu`, then `cargo test --release --test matrix -- --nocapture`. It prints
   the card's name and two errors, and passes. **If it fails, stop and report
   what it printed**: "drops what a sum rounds away" means the driver rearranges
   sums and the shader needs changing here.
3. `cargo build --release --example box_on_card`, then `cd ..`. The program may
   land in `target\release\examples` or `gpu\target\release\examples`; use
   whichever has it.
4. Run these one at a time, detached, so they outlive the tool call. Each uses
   every core as well as the card.

```powershell
Set-Location E:\Projects\phys-beads
Add-Type -Name P -Namespace W -MemberDefinition '[DllImport("kernel32.dll")] public static extern uint SetThreadExecutionState(uint f);'
[W.P]::SetThreadExecutionState([uint32]"0x80000001") | Out-Null
$x = @(".\target\release\examples\box_on_card.exe", ".\gpu\target\release\examples\box_on_card.exe") | Where-Object { Test-Path $_ } | Select-Object -First 1
$o = "runs/e8f/hogg/card/results"; New-Item -ItemType Directory -Force $o | Out-Null
$env:PHYS_PROFILE = "1"; $env:TOL = "1e-7"
$env:CARD = "0"; & $x runs/e8f/hogg/surface/pilot/boxes.txt "$o/w8-processor" train00 *> "$o/w8-processor.log"
$env:CARD = "1"; & $x runs/e8f/hogg/surface/pilot/boxes.txt "$o/w8-card" train00 *> "$o/w8-card.log"
& $x runs/e8f/hogg/faster/w27.txt "$o/w27-card" w27 *> "$o/w27-card.log"
"card runs finished $(Get-Date)" >> "$o/w27-card.log"
```

   The first two are eight waters without and with the card, some minutes each;
   both should give -611.13889 and forces alike to 1e-5. The third is 27 waters
   with forces, which has never been finished anywhere.
5. The 27-water run is the large one: before the latest reductions it reached
   9 GB. Close what you can of your own beforehand. If the machine falls below
   1 GB free, stop that one process and report how far it got. It saves itself
   (`.part`) after each visit to the full grid, and the same command resumes it.
6. Watch and note: the peak memory of each process, the card's use and memory
   from `nvidia-smi` once in the middle of each card run, and any driver reset
   (the display going black, or "device lost" in a log).
7. When each run ends, commit its files under `runs/e8f/hogg/card/results`
   (logs too, not `.part` files) and push to `claude/card-pc`.
8. Report the energies, the seconds for the solve and the forces of each, and
   what 6 found.
