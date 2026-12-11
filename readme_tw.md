# Voronoi 細胞格模擬 + Simple ODE 圖形化介面

[English](README.md)

---

## ⚠️ 安全警告 (英文原文)

**此應用程式允許使用者在 GUI 中直接輸入並執行任意 Python 程式碼，用於 ODE 與顏色函數。**

- **請勿在任何公開、共用或不受信任的環境中執行此程式。**
- 任何在 ODE 或顏色函數文字框中輸入的程式碼，將與執行此程式的使用者擁有相同權限執行。
- 惡意或錯誤的程式碼可能：
  - 刪除或修改檔案
  - 存取敏感資料
  - 造成系統當機或凍結
  - 安裝或執行其他程式
- 目前版本 **未實作沙箱機制或程式碼限制**。

**在執行任何模擬之前，務必仔細檢閱您於 ODE 與顏色函數欄位中輸入的程式碼。**

> 本程式僅供在可受信任的本地環境中使用。若要公開部署，需自行新增程式碼沙箱與其他安全保護措施。

---

一個基於 PyQt6 的現代化互動 GUI，用於模擬與視覺化基於 Voronoi 鋪網的細胞 Notch 訊號模型。\\
此工具允許您設計、預覽並模擬各種細胞佈局與移動規則，並將結果匯出為影片與圖表。

![image](https://github.com/user-attachments/assets/5ef617fc-364e-4fae-ac55-20dfa61ec0b4)
---

## 功能介紹

- **單一視窗介面**：左側面板集中所有設定，右側面板即時預覽與結果。
- **彈性細胞網格生成**：蜂巢、隨機、規則網格、自訂或檔案匯入。
- **互動式預覽**：可用滑鼠拖曳、加入或刪除細胞；Voronoi 圖會即時更新。
- **多種細胞移動模式**：支援隨機移動、遠離中心、趨向延伸與鄰域排斥等組合。
- **ODE 與參數編輯**：可直接在 GUI 中修改 ODE 與模擬參數。
- **避免滾輪誤改參數**：滑鼠滾輪僅用於捲動設定頁面，不會改變數值欄位、滑桿或未展開的下拉選單，即使欄位已取得焦點也一樣。請用鍵盤輸入、方向鍵或元件按鈕調整數值。
- **模擬與動畫**：執行完整模擬並預覽或匯出動畫與濃度曲線圖。
- **逐 step 色階**：Preview 與 Results 的 Colorbar 會自動使用目前 step 的最小值與最大值。
- **可追蹤的原始資料**：每個模擬細胞都有持續不變的 `cell_id`，並支援分裂與凋亡後的追蹤。
- **批次下載**：一次匯出設定、影片、圖表、Excel 原始資料與 HDF5 數值資料到指定資料夾。
- **狀態列與進度條**：隨時掌握當前狀態與進度。
- **健全的日誌系統**：所有操作與錯誤均會記錄於檔案並顯示在 GUI 中。

---

## 安裝方式

**Windows 直接執行版：** 從 [GitHub Releases](https://github.com/LBK888/Voronoi_Cell_ODE/releases) 下載 `VoronoiCellODE.exe`，不需安裝 Python 或 FFmpeg。設定保存在使用者資料夾，詳細說明與自行打包方式見 [Windows 發行指南](docs/windows-release.md)。

Windows 可攜 ZIP 會將可編輯的 `templates/` 放在 EXE 旁。可在 **Templates → Save Current Model as Template** 儲存新模板，或拖曳 JSON 到主視窗載入。需要由 agent 執行時，在 **Agent → Enable Agent CLI** 啟用，再開啟 **Connection Instructions** 複製操作說明。[Agent CLI 指南](docs/agent-cli.md)

1. **複製此倉庫**

   ```bash
   git clone https://github.com/LBK888/Voronoi_Cell_ODE
   cd Voronoi_Cell_ODE
   ```

2. **安裝相依套件**\
   建議使用虛擬環境：

   ```bash
   pip install -r requirements.txt
   ```

---

## 關於動畫匯出 (mp4)

**若要將動畫匯出為 .mp4，必須先於系統安裝 **[**FFMPEG**](https://ffmpeg.org/)**。**

- **Windows**：至官方網站下載 FFMPEG，並將 ffmpeg/bin 路徑加入系統 PATH。
- **macOS**：使用 Homebrew 安裝：`brew install ffmpeg`
- **Linux**：透過套件管理工具安裝，例如：`sudo apt install ffmpeg`

若未安裝或未設置於 PATH，matplotlib 將無法輸出 mp4，匯出時會出現錯誤。

---

## 如何啟動

1. **啟動 GUI**

   for Windows:  

   ```bash
   start.bat
   ```

   或：

   ```bash
   python -m gui.main_window
   ```

2. **首次啟動**

   - 主視窗將開啟，左側為所有設定，右側為預覽區。

---

## 使用手冊

### 1. **細胞網格設定**

- **Grid Mode（網格模式）**：可選蜂巢 (Honeycomb)、隨機 (Random)、規則網格 (Regular Grid)、匯入檔案 (Import from file) 或六角規則列 (Hexagonal, regular rows)。
  - **蜂巢**：每隔一列錯開半個細胞，列距為一個細胞間距，與舊版相同。
  - **六角規則列**：列距為√3/2個細胞間距，每個細胞和六個鄰居的距離都是一個細胞間距。
- **網格參數**：設定網格形狀、細胞間距與位置隨機度。細胞間距會等比例縮放整個格點與隨機偏移；間距為1.0時，蜂巢佈局與舊版相同。

### 2. **細胞移動模式**

- 勾選一或多種移動規則：
  - 隨機移動 (Basic Random Movement)
  - 遠離中心 (Move Away From Center)
  - 趨向延伸 (Convergent Extension)
  - 鄰域排斥 (Repulsion: Neighbors, No Outer)
  - 細胞分裂 (Cell Division)（僅模擬中有效，預覽暫不支援互動）
  - 細胞凋亡 (Apoptosis)（同上）
- 移動限制（在移動規則下方）：
  - **Repulsion range（排斥距離）**：距離小於此值的鄰居會互相推開，預設1.5個細胞間距（與舊版相同）。設為初始細胞間距或更小，組織就不會持續擴張。
  - **CE minimum spacing（CE最小間距）**：大於0時，趨向延伸讓細胞停在中線，不越過中線來回跳動，CE本身的移動也不會讓兩個細胞靠得比此距離更近；隨機移動與排斥仍可能讓細胞靠近。預設0為舊規則，細胞可能擠到幾乎重疊。
  - **Confine cells to the starting bounding box（限制在起始範圍內）**：細胞移出起始佈局的外接矩形（四邊各加半個細胞間距）時，會被反射回範圍內。
  - 這些限制用於模擬與Experiments分頁；預覽中的 **Apply Movement** 仍使用舊規則。

### 3. **ODE 與參數**

- 直接於文字框中編輯 ODE 函數與模擬參數。

### 4. **模擬參數**

- 設定模擬時間 (`T`)、重複次數 (replicate) 與重複組數 (repeats)。

### 5. **預覽與編輯**

- 按下 **Preview** 生成並顯示目前的細胞佈局。
- 在預覽模式中可：
  - **拖曳** 細胞至新位置
  - **左鍵點擊** 新增細胞
  - **右鍵點擊** 刪除細胞
  - Voronoi 圖將即時更新

### 6. **套用移動**

- 按下 **Apply Movement**，將所選移動規則套用至目前細胞佈局。

### 7. **執行模擬**

- 按下 **Run Simulation**，以目前參數執行完整模擬。
- 模擬完成後會自動預覽動畫。

### 8. **下載結果**

- 按下 **Download Results** 匯出：
  - 模擬設定 (`config.json`)
  - 動畫影片 (`simulation.mp4`)
  - 濃度圖 (`concentration.pdf`)
  - Excel 原始資料 (`cells.xlsx`)
  - 壓縮數值資料 (`cells.h5`)
- 選擇欲儲存的資料夾。

#### Excel 原始資料欄位

`cells.xlsx` 中每一列代表某個細胞在某個模擬 step 的資料：

- `cell_id`：持續不變的細胞識別碼。既有細胞會保留 ID；子細胞會取得新 ID；細胞凋亡後，存活細胞不會重新編號。
- `T`：完整的模擬時間單位。
- `step`：`T` 之內的子步驟。
- `t`：連續 step 編號，公式為 `T * max_step + step`；其中 `max_step = round(1 / dT)`，且最小值為 1。
- `x`、`y`：該 step 的細胞位置。
- `Y[0]`、`Y[1]`……：ODE 狀態變數數值。

### 9. **Colorbar 範圍**

- 匯出的 MP4 現在與 GUI 共用色條邏輯，每個影格都包含標籤與當下的濃度範圍。複雜的色彩對應可用 `params['colorbars']` 明確設定，見[腳本指南](docs/README_tw.md)。
- Preview 與 Results 區域中的每個 Colorbar，都會依目前顯示 step 的最小值與最大值更新。
- 接受 `global_bounds` 參數的自訂色彩函式仍可相容。為了相容既有設定檔，參數名稱維持不變，但現在傳入的是目前 step 的範圍，而非整段模擬的共同範圍。

### 10. **狀態與進度**

- 狀態列（最下方）顯示當前操作、錯誤訊息與日誌。
- 進度條顯示模擬與匯出進度。

### 11. **單張圖與剪貼簿**

- **Save Frame** 預設儲存 PDF 向量圖，可選 SVG 或 PNG。PDF 使用可編輯字型；細胞、多邊形與色條保留向量形式。
- 在模擬結果圖按**滑鼠右鍵 → Copy current image**，即可把目前影格連同色條複製到剪貼簿，直接貼入簡報或文件。剪貼簿使用 PNG 圖像；需編輯圖形時請另存 PDF／SVG。
- 細胞濃度曲線與實驗熱圖也支援右鍵複製／另存。初始格點預覽區的右鍵仍是刪除細胞。

### 12. **Experiments 數值分析**

- 在 **Run 後方的 Experiments 分頁**，設定 X／Y 軸為模型參數或某物質的初始濃度，並指定上下限、取樣數與線性／對數間距。
- 選擇觀察物質，以及終點空間平均、標準差、CV，或末段時間窗的平均／振幅。可設定每像素重複次數和亂數種子，背景執行並可取消。
- **Save Heatmap...** 預設匯出 PDF；**Export Data...** 儲存每次試驗的 CSV 與完整設定 JSON。
- 操作、統計定義、灰色失敗像素與重現方式請見 [Experiments 使用說明](docs/experiments.md)。

### 13. **從論文公式建立模型的 AI skill**

- 專案內附 [paper-to-voronoi-ode](skills/paper-to-voronoi-ode/SKILL.md)，提供公式／變數對照、ODE／參數／色彩／mechanics 介面、JSON 設定範例及驗證工具。其他 agent 可依根目錄 `AGENTS.md` 找到它。
- 此工作區的原始碼與文件維護在 pCloud 專案；執行與測試使用 `F:\Voronoi_Cell_ODE\.venv\Scripts\python.exe`，不必在 pCloud 資料夾安裝 venv。

---

## 常見問題 (FAQ)

**Q: GUI 無法啟動或啟動即當機？**\
A: 請確認已安裝所有相依套件 (`pip install -r requirements.txt`)，且 Python 版本為 3.7 以上。

**Q: 如何匯入自訂細胞座標？**\
A: 在「Grid Mode」選擇「Import from file」，選擇含有兩欄 (x, y) 的 CSV 或 TXT 檔。

**Q: 是否可組合多種移動規則？**\
A: 可以！勾選多種移動模式，它們將按順序依次套用。

**Q: 細胞分裂與凋亡為何無法在預覽中互動？**\
A: 這些功能在模擬引擎中已支援，但尚未整合至互動預覽中，可於完整模擬中使用。

**Q: 日誌檔案儲存位置？**\
A: 所有日誌皆儲存於專案根目錄的 `app.log`。

**Q: 模擬速度過慢或 GUI 冻結？**\
A: 大型網格或長時間模擬會耗時，未來版本可能會新增背景執行支援。

**Q: 如何重置為預設 ODE 或參數？**\
A: 重新啟動 GUI 即可載入預設值。

---

## 授權條款

本專案採 CC BY-NC 4.0 授權。\
詳見 [LICENSE](https://creativecommons.org/licenses/by-nc/4.0/) 。

---

## 聯絡方式
- Email：liaobk@email.ntou.edu.tw
- Lab Web page： http://lbk.tw/
有任何問題、回報或功能建議，歡迎於 GitHub 開 issue 或聯絡維護者。

