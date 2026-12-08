# Voronoi Cell ODE — Windows 64-bit

## 直接執行 / Run without Python

下載 Release 的 `VoronoiCellODE.exe`，或解壓縮 Windows ZIP 後，雙擊 `VoronoiCellODE.exe`。不需要安裝 Python、venv 或 FFmpeg。第一次啟動需解壓縮內附的科學運算函式庫，可能需要稍候。

Download `VoronoiCellODE.exe` from the release, or extract the Windows ZIP and double-click the executable. Python and FFmpeg are bundled. The first startup can take a moment while libraries are extracted. This build targets 64-bit Windows 10/11 and is not digitally signed.

設定與日誌會保存在 `%LOCALAPPDATA%\VoronoiCellODE`，不會寫入 EXE 的暫存解壓縮位置，也不需要以系統管理員執行。更新 EXE 不會覆蓋既有設定。

Settings and logs persist in `%LOCALAPPDATA%\VoronoiCellODE`. The Windows ZIP includes a separate `templates/` folder beside the EXE. If you downloaded the EXE by itself, extract the templates ZIP beside it. The Templates menu refreshes when opened and also lists templates saved in `%LOCALAPPDATA%\VoronoiCellODE\templates`. A user template takes precedence when both folders have the same filename.

Windows ZIP 解壓後，內建範例位於 EXE 旁的 `templates/` 資料夾。只下載 EXE 時，可把模板 ZIP 解壓到同一資料夾。透過 **Templates → Save Current Model as Template** 儲存目前模型，也可把單一 JSON 拖到視窗或使用 **Open Model JSON**。載入後按 **Run Simulation** 執行。

Enable automation under **Agent → Enable Agent CLI**, then open **Connection Instructions** to copy the invocation and report format. See the [Agent CLI guide](agent-cli.md).

## This release

v2026.12.08 excludes every tissue boundary cell from Experiments statistics, the animation viewport and area/random division and apoptosis. A boundary cell has an open or empty Voronoi region, or a closed region with a vertex outside the convex hull of the cell centres. Earlier releases missed edge cells with long closed polygons, so area-mode division often picked them and could place daughters outside the tissue.

v2026.12.08 的 Experiments 統計、動畫取景，以及 area／random 分裂與凋亡，都排除組織邊界細胞。邊界細胞是 Voronoi 區域開放或為空的細胞，或封閉多邊形有頂點落在細胞中心凸包外的細胞。舊版漏掉了多邊形很長的邊緣細胞，area 模式常挑到它們分裂，子細胞可能被放到組織外。

The application executes user-authored Python model code. Use trusted models on your own computer, as described in the main project README.

## Rebuild from source

Use the runtime checkout on Windows with 64-bit Python 3.12:

```powershell
.\.venv\Scripts\python.exe -m pip install -r requirements.txt -r packaging\requirements-windows.txt -c packaging\constraints-windows.txt
.\.venv\Scripts\python.exe -m unittest discover -s tests -v
.\.venv\Scripts\python.exe packaging\build_windows.py --version 2026.12.08
```

Build outputs stay in `build/` and `dist/`. The packaged smoke test checks the GUI, external templates, model execution, exports, editors and headless CLI jobs. `SHA256SUMS.txt` identifies the EXE and ZIP files. `third_party/` in the Windows ZIP contains dependency licenses, build package versions and FFmpeg source/build links.

PyInstaller references: [spec files](https://pyinstaller.org/en/stable/spec-files.html), [runtime resource paths](https://pyinstaller.org/en/stable/runtime-information.html). FFmpeg binary distribution: [imageio-ffmpeg](https://github.com/imageio/imageio-ffmpeg), [Gyan builds and sources](https://www.gyan.dev/ffmpeg/builds/).
