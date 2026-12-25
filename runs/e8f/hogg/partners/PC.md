# 27 waters again, then pairs with dispersion: for the session on the PC

Work only in the worktree `E:\Projects\phys-beads`. Leave `E:\Projects\phys`
and its untracked files alone, edit no source, open no pull request, and stop
no program you did not start.

1. In `E:\Projects\phys-beads`: `git fetch origin claude/e8f-orchestrator`, then
   `git switch -c claude/partners-pc FETCH_HEAD`. This file being there is the
   check that it is the right commit. `overnight.log` may stay where it is.
2. `cargo build --release --example pair_partners`, then `cd gpu`,
   `cargo build --release --example box_on_card`, `cd ..`. The second may land in
   `target\release\examples` or `gpu\target\release\examples`; use whichever is
   newer.
3. Run these one after another, detached, so they outlive the tool call. Each
   uses every core.

```powershell
Set-Location E:\Projects\phys-beads
Add-Type -Name P -Namespace W -MemberDefinition '[DllImport("kernel32.dll")] public static extern uint SetThreadExecutionState(uint f);'
[W.P]::SetThreadExecutionState([uint32]"0x80000001") | Out-Null
$x = @(".\target\release\examples\box_on_card.exe", ".\gpu\target\release\examples\box_on_card.exe") | Where-Object { Test-Path $_ } | Get-Item | Sort-Object LastWriteTime -Descending | Select-Object -First 1
$o = "runs/e8f/hogg/partners"
$env:PHYS_PROFILE = "1"; $env:TOL = "1e-7"
& $x runs/e8f/hogg/faster/w27.txt "$o/w27" w27 *> "$o/w27.log"
Remove-Item Env:PHYS_PROFILE; $env:TOL = "1e-8"; $env:GRIDS = "30,8;50,12"
& .\target\release\examples\pair_partners.exe runs/e8f/hogg/overnight/pairs.txt "$o/results" one cc1 ww1 wc1 cc2 ww2 wc2 *> "$o/pairs.log"
"finished $(Get-Date)" >> "$o/pairs.log"
```

   **27 waters**, with forces. Last time it ran out of memory as the first large
   matrix was made; that step now takes a quarter of what it did. It has been
   measured at 7.3 GB before a further cut; the page file has been enlarged for it.
   Close what you can of your own beforehand. If the machine falls below 0.7 GB
   free, or an allocation fails, stop that one process and go on to the pairs;
   the `.part` file it leaves lets the same command carry on.

   **The pairs**: 602 of them, perhaps half a minute each, so some five hours.
   Finished ones are skipped, so the same command carries on after a stop. The
   cloud does the first hundred of each kind (`cc0`, `ww0`, `wc0`).
4. While the 27 waters run, note the peak memory and, once, what `nvidia-smi`
   says. About once an hour, commit the new files under
   `runs/e8f/hogg/partners/results` and push to `claude/partners-pc`; the 27
   waters' result and log as soon as it ends (not `.part` files).
5. Report the 27 waters' energy and seconds for the solve and the forces as soon
   as they are there, and at the end how many pairs are done and any whose
   `converged` line says `false`.
