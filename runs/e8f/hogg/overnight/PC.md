# The overnight queue, for the session on the PC

Work only in the worktree `E:\Projects\phys-beads`. Leave `E:\Projects\phys`
and its untracked files alone, edit no source, open no pull request, and stop
no program you did not start.

1. In `E:\Projects\phys-beads`: `git fetch origin claude/e8f-orchestrator`, then
   `git switch -c claude/overnight-pc FETCH_HEAD`. This file being there is the
   check that it is the right commit.
2. `cargo build --release --example surface_box`.
3. Write the script below to a file outside the repository, and start it
   detached, so that it outlives the tool call that starts it. It asks Windows
   not to sleep while it runs and changes no power setting.

```powershell
Set-Location E:\Projects\phys-beads
Add-Type -Name P -Namespace W -MemberDefinition '[DllImport("kernel32.dll")] public static extern uint SetThreadExecutionState(uint f);'
[W.P]::SetThreadExecutionState([uint32]"0x80000001") | Out-Null
$x = ".\target\release\examples\surface_box.exe"; $q = "runs/e8f/hogg/overnight"; $o = "$q/results"
Remove-Item Env:ENERGY -ErrorAction SilentlyContinue
& $x runs/e8f/hogg/surface/pilot/boxes.txt $o train00 *>> overnight.log
$env:ENERGY = "1"
& $x "$q/pairs.txt" $o one ww wc cc *>> overnight.log
& $x "$q/hot-rings.txt" $o h0 *>> overnight.log
"queue finished $(Get-Date)" >> overnight.log
```

   Run one job at a time: each solve already uses every core. If it is cut off,
   run the same script again; finished results are skipped.
4. The first job is eight waters with forces, perhaps 20 to 30 minutes. Its peak
   memory has not been measured. If it takes the machine below 1 GB free, stop
   that one process; the script goes on to the pairs. Say so in the report.
5. About once an hour, commit the new `runs/e8f/hogg/overnight/results/*.txt`
   (not `.part` files, not `overnight.log`) and push to
   `claude/overnight-pc`. Do it at the end too.
6. At the end, or when asked, report: how many of the 1,191 results are there,
   any whose `converged` line does not begin with `converged true`, the
   `train00` energy with its seconds for the solve and the forces, and the
   typical seconds a solve for `ww`, `wc`, `cc` and `h0`.

Expected: about half an hour for the first, three to four hours for the 902
pairs, four hours for the 288 rings.
