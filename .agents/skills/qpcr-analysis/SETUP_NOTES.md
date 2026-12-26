# Setup Notes for Human Operator (Not for Agent Execution)

These steps are for you to run manually to provision a locked-down, non-editable operator environment for `qpcr-analysis`.

## 0. Installing the Skill

- **From a repo clone:** `.agents/skills/` is auto-discovered by Agents-spec tools when working inside the repository.
- **For pure operators working outside the repo (recommended):** Copy `.agents/skills/qpcr-analysis/` to your global skills folder (e.g. `~/.agents/skills/qpcr-analysis/` or `~/.gemini/config/skills/qpcr-analysis/`) so the operator skill is available in data directories without exposing `qpcr-pipeline-dev` or the dev repo.

## 1. Create a Dedicated Operator Virtual Environment & Install a Tagged Release

Keep any editable development clone separate from the operator environment.

### Option A: Install from the GitHub Release Wheel (Recommended)

Download `qpcr_analysis_pipeline-X.Y.Z-py3-none-any.whl` (and optionally `SHA256SUMS.txt` and `expected_release.json`) from the GitHub Release for tag `vX.Y.Z`, then install it into a dedicated venv:

```powershell
# Windows (PowerShell)
python -m venv C:\path\to\qpcr-operator-venv
C:\path\to\qpcr-operator-venv\Scripts\python.exe -m pip install qpcr_analysis_pipeline-X.Y.Z-py3-none-any.whl
```

```bash
# Linux (bash)
python3 -m venv ~/qpcr-operator-venv
~/qpcr-operator-venv/bin/python -m pip install qpcr_analysis_pipeline-X.Y.Z-py3-none-any.whl
```

### Option B: Install from a Tagged Source Checkout

```powershell
# Windows (PowerShell)
git clone https://github.com/kbipinkumar/qpcr-analysis-pipeline.git C:\path\to\qpcr-release-checkout
cd C:\path\to\qpcr-release-checkout
git checkout vX.Y.Z

python -m venv C:\path\to\qpcr-operator-venv
C:\path\to\qpcr-operator-venv\Scripts\python.exe -m pip install .
```

```bash
# Linux (bash)
git clone https://github.com/kbipinkumar/qpcr-analysis-pipeline.git ~/qpcr-release-checkout
cd ~/qpcr-release-checkout
git checkout vX.Y.Z

python3 -m venv ~/qpcr-operator-venv
~/qpcr-operator-venv/bin/python -m pip install .
```

## 2. Configure `LOCAL_CONFIG.md` and `expected_release.json`

In your `qpcr-analysis` skill folder:
1. Copy `LOCAL_CONFIG.example.md` to `LOCAL_CONFIG.md` (gitignored) and set `PYTHON_EXE` to `C:\path\to\qpcr-operator-venv\Scripts\python.exe` (Windows) or `/home/<user>/qpcr-operator-venv/bin/python` (Linux).
2. Copy `expected_release.example.json` to `expected_release.json` (gitignored), or download `expected_release.json` directly from the GitHub Release assets for tag `vX.Y.Z` to verify independently.
3. Alternatively, compute the hash locally with:

```powershell
# Windows (PowerShell)
C:\path\to\qpcr-operator-venv\Scripts\python.exe scripts/verify_unmodified.py --print-hash
```

```bash
# Linux (bash)
~/qpcr-operator-venv/bin/python scripts/verify_unmodified.py --print-hash
```

Paste the printed `version` and `tree_sha256` into `expected_release.json` (leave `"allow_editable": false`).

## 3. Recommended Hardening (Permissions & Sandboxing)

> **Note:** Skill text is guidance only; actual enforcement comes from your agent tool's permissions and sandbox configuration. You must confirm how your specific agent tool configures these rules, as this skill does not know your client's settings schema.

Recommended controls for operator sessions:
- **Deny edit/write access** to the installed `qpcr_pipeline` package directory, both skill folders (`qpcr-analysis/` and `qpcr-pipeline-dev/`), and the development repository.
- **Require explicit user approval** for any shell command not listed in `qpcr-analysis/SKILL.md`.
- **Scope `BypassSandbox` permissions** (if used on Windows for Windows Store Python or LibreOffice) strictly to the configured `PYTHON_EXE` interpreter and `soffice` (`soffice.com`) only — never grant blanket `BypassSandbox` access.
