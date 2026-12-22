# WSL editing note

This repository lives in Ubuntu WSL at `/root/pyTomo`. Windows sandboxed commands may fail to launch WSL with `Wsl/Service/E_ACCESSDENIED`; that can be a sandbox restriction, not a broken WSL installation. When needed, request an outside-sandbox `exec_command` for `wsl.exe -d Ubuntu ...`.

For source edits, run Python inside WSL so paths and permissions refer to the Linux repository. Nested PowerShell/Bash/Python quoting can corrupt heredocs or strings. A reliable approach is to base64-encode the Python edit script in PowerShell, then execute it in WSL:

```powershell
$script = @'
from pathlib import Path
p = Path.home() / "pyTomo/path/to/file.py"
text = p.read_text()
text = text.replace("old text", "new text", 1)
p.write_text(text)
'@
$b64 = [Convert]::ToBase64String([Text.Encoding]::UTF8.GetBytes($script))
wsl.exe -d Ubuntu -- bash -lc "echo $b64 | base64 -d | python"
```

After editing, inspect the diff and run `python -m py_compile` on changed Python modules from `~/pyTomo`. Avoid editing via the Windows `\\wsl.localhost\Ubuntu\root\pyTomo` mount when the patch tool cannot write through it.
