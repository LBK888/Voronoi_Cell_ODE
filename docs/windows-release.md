# Voronoi Cell ODE — Windows 64-bit

## 直接執行 / Run without Python

下載 Release 的 `VoronoiCellODE.exe`，或解壓縮 Windows ZIP 後，雙擊 `VoronoiCellODE.exe`。不需要安裝 Python、venv 或 FFmpeg。第一次啟動需解壓縮內附的科學運算函式庫，可能需要稍候。

Download `VoronoiCellODE.exe` from the release, or extract the Windows ZIP and double-click the executable. Python and FFmpeg are bundled. The first startup can take a moment while libraries are extracted. This build targets 64-bit Windows 10/11 and is not digitally signed.

設定與日誌會保存在 `%LOCALAPPDATA%\VoronoiCellODE`，不會寫入 EXE 的暫存解壓縮位置，也不需要以系統管理員執行。更新 EXE 不會覆蓋既有設定。

Settings and logs persist in `%LOCALAPPDATA%\VoronoiCellODE`. The Windows ZIP includes a separate `templates/` folder beside the EXE. If you downloaded the EXE by itself, extract the templates ZIP beside it. The Templates menu refreshes when opened and also lists templates saved in `%LOCALAPPDATA%\VoronoiCellODE\templates`. A user template takes precedence when both folders have the same filename.

Windows ZIP 解壓後，內建範例位於 EXE 旁的 `templates/` 資料夾。只下載 EXE 時，可把模板 ZIP 解壓到同一資料夾。透過 **Templates → Save Current Model as Template** 儲存目前模型，也可把單一 JSON 拖到視窗或使用 **Open Model JSON**。載入後按 **Run Simulation** 執行。

Enable automation under **Agent → Enable Agent CLI**, then open **Connection Instructions** to copy the invocation and report format. See the [Agent CLI guide](agent-cli.md).

## This release

v2026.12.12 includes PR #2: corrected Euler evaluation times and honeycomb scaling, a regular hexagonal grid, and optional movement limits. It also keeps the light main window readable when Windows uses dark mode. The code editors retain their dark backgrounds. Frozen smoke tests verify JSON drops into the parameters, ODE editor and preview, plus startup with a dark system palette. See the [full release notes](releases/v2026.12.12.md) for model compatibility details.

v2026.12.12 整合 PR #2 的 Euler 時間點、蜂巢間距修正、六角規則列與移動限制，並修正 Windows 深色模式下主視窗明暗配色混用的可讀性問題。程式碼編輯區保留深色背景。打包後測試直接驗證 JSON 拖曳開啟及深色系統配色下的啟動。模型相容性詳見[完整更新紀錄](releases/v2026.12.12.md)。

The application executes user-authored Python model code. Use trusted models on your own computer, as described in the main project README.

## Rebuild from source

Use the runtime checkout on Windows with 64-bit Python 3.12:

```powershell
.\.venv\Scripts\python.exe -m pip install -r requirements.txt -r packaging\requirements-windows.txt -c packaging\constraints-windows.txt
.\.venv\Scripts\python.exe -m unittest discover -s tests -v
.\.venv\Scripts\python.exe packaging\build_windows.py --version 2026.12.12
```

Build outputs stay in `build/` and `dist/`. The packaged smoke test checks the GUI, external templates, model execution, exports, editors and headless CLI jobs. `SHA256SUMS.txt` identifies the EXE and ZIP files. `third_party/` in the Windows ZIP contains dependency licenses, build package versions and FFmpeg source/build links.

PyInstaller references: [spec files](https://pyinstaller.org/en/stable/spec-files.html), [runtime resource paths](https://pyinstaller.org/en/stable/runtime-information.html). FFmpeg binary distribution: [imageio-ffmpeg](https://github.com/imageio/imageio-ffmpeg), [Gyan builds and sources](https://www.gyan.dev/ffmpeg/builds/).
