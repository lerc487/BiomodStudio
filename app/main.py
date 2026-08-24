from __future__ import annotations

import csv
import json
import os
import queue
import subprocess
import sys
import threading
from pathlib import Path
import tkinter as tk
from tkinter import filedialog, messagebox, ttk


APP_NAME = "BiomodStudio"


def app_root() -> Path:
    if getattr(sys, "frozen", False):
        return Path(sys.executable).resolve().parent
    return Path(__file__).resolve().parents[1]


def bundled_path(*parts: str) -> Path:
    base = Path(getattr(sys, "_MEIPASS", app_root()))
    candidate = base.joinpath(*parts)
    if candidate.exists():
        return candidate
    return app_root().joinpath(*parts)


def find_rscript() -> Path | None:
    override = os.environ.get("BIOMOD_STUDIO_RSCRIPT")
    candidates = [
        Path(override) if override else None,
        app_root() / "runtime" / "R" / "bin" / "Rscript.exe",
        Path(r"C:\Program Files\R\R-4.4.2\bin\Rscript.exe"),
    ]
    for path in candidates:
        if path and path.exists():
            return path
    return None


class BiomodStudioApp(tk.Tk):
    def __init__(self) -> None:
        super().__init__()
        self.title(f"{APP_NAME} — 多物种分布建模")
        self.geometry("1040x760")
        self.minsize(900, 680)
        self.log_queue: queue.Queue[str] = queue.Queue()
        self.process: subprocess.Popen[str] | None = None
        self.variables: dict[str, tk.Variable] = {}
        self.algorithm_vars: dict[str, tk.BooleanVar] = {}
        self._build_ui()
        self.after(150, self._drain_log_queue)

    def _v(self, name: str, default: str = "") -> tk.StringVar:
        value = tk.StringVar(value=default)
        self.variables[name] = value
        return value

    def _bool_v(self, name: str, default: bool = False) -> tk.BooleanVar:
        value = tk.BooleanVar(value=default)
        self.variables[name] = value
        return value

    def _build_ui(self) -> None:
        style = ttk.Style(self)
        if "vista" in style.theme_names():
            style.theme_use("vista")

        header = ttk.Frame(self, padding=(16, 12))
        header.pack(fill="x")
        ttk.Label(header, text="BiomodStudio", font=("Segoe UI", 18, "bold")).pack(side="left")
        ttk.Label(header, text="便携式多物种分布建模", font=("Microsoft YaHei UI", 10)).pack(side="left", padx=14)

        notebook = ttk.Notebook(self)
        notebook.pack(fill="both", expand=True, padx=14)
        self.data_tab = ttk.Frame(notebook, padding=14)
        self.env_tab = ttk.Frame(notebook, padding=14)
        self.model_tab = ttk.Frame(notebook, padding=14)
        self.run_tab = ttk.Frame(notebook, padding=14)
        notebook.add(self.data_tab, text="1 物种数据")
        notebook.add(self.env_tab, text="2 环境变量")
        notebook.add(self.model_tab, text="3 建模参数")
        notebook.add(self.run_tab, text="4 运行与日志")
        self._build_data_tab()
        self._build_env_tab()
        self._build_model_tab()
        self._build_run_tab()

        status = ttk.Frame(self, padding=(14, 8))
        status.pack(fill="x")
        self.status_var = tk.StringVar(value="就绪")
        ttk.Label(status, textvariable=self.status_var).pack(side="left")
        self.progress = ttk.Progressbar(status, mode="indeterminate", length=220)
        self.progress.pack(side="right")

    def _row_entry(self, parent: ttk.Frame, row: int, label: str, key: str,
                   default: str = "", browse: str | None = None) -> ttk.Entry:
        ttk.Label(parent, text=label).grid(row=row, column=0, sticky="w", pady=6)
        entry = ttk.Entry(parent, textvariable=self._v(key, default), width=75)
        entry.grid(row=row, column=1, sticky="ew", padx=8, pady=6)
        if browse == "file":
            ttk.Button(parent, text="浏览…", command=lambda: self._choose_file(key)).grid(row=row, column=2)
        elif browse == "dir":
            ttk.Button(parent, text="浏览…", command=lambda: self._choose_dir(key)).grid(row=row, column=2)
        parent.columnconfigure(1, weight=1)
        return entry

    def _build_data_tab(self) -> None:
        tab = self.data_tab
        self._row_entry(tab, 0, "物种数据 CSV", "occurrence_file", browse="file")

        ttk.Label(tab, text="表格结构").grid(row=1, column=0, sticky="w", pady=6)
        mode = ttk.Combobox(tab, textvariable=self._v("table_mode", "single"), state="readonly",
                            values=("single", "long", "wide"), width=25)
        mode.grid(row=1, column=1, sticky="w", padx=8)
        mode.bind("<<ComboboxSelected>>", lambda _e: self._update_mode_help())

        self._row_entry(tab, 2, "经度列名", "lon_col", "lon")
        self._row_entry(tab, 3, "纬度列名", "lat_col", "lat")
        self._row_entry(tab, 4, "物种名称（single）", "single_species", "Target_species")
        self._row_entry(tab, 5, "物种名称列（long）", "species_col", "species")
        self._row_entry(tab, 6, "响应列（可留空）", "response_col", "presence")

        ttk.Label(tab, text="调查数据类型").grid(row=7, column=0, sticky="w", pady=6)
        ttk.Combobox(tab, textvariable=self._v("observation_type", "presence_only"), state="readonly",
                     values=("presence_only", "presence_absence"), width=25).grid(row=7, column=1, sticky="w", padx=8)

        buttons = ttk.Frame(tab)
        buttons.grid(row=8, column=1, sticky="w", padx=8, pady=12)
        ttk.Button(buttons, text="读取列名", command=self._inspect_csv).pack(side="left")
        self.csv_info = ttk.Label(buttons, text="")
        self.csv_info.pack(side="left", padx=12)

        self.mode_help = ttk.Label(tab, wraplength=780, foreground="#444")
        self.mode_help.grid(row=9, column=0, columnspan=3, sticky="w", pady=12)
        self._update_mode_help()

    def _build_env_tab(self) -> None:
        tab = self.env_tab
        self._row_entry(tab, 0, "环境栅格目录", "environment_dir", browse="dir")
        self._row_entry(tab, 1, "变量名（逗号分隔，可留空）", "selected_variables", "")
        self._row_entry(tab, 2, "相关性阈值", "correlation_threshold", "0.7")
        self._row_entry(tab, 3, "最多保留变量数", "max_variables", "8")
        ttk.Label(
            tab,
            text="支持 ASC、TIF/TIFF、GRD。留空变量名时，后端会按相关性和变量离散度自动筛选；正式研究仍建议根据物种生态学人工确认。",
            wraplength=800,
            foreground="#444",
        ).grid(row=4, column=0, columnspan=3, sticky="w", pady=14)

    def _build_model_tab(self) -> None:
        tab = self.model_tab
        algo_frame = ttk.LabelFrame(tab, text="算法", padding=10)
        algo_frame.grid(row=0, column=0, columnspan=4, sticky="ew")
        defaults = {"GLM", "GAM", "GBM", "RF", "MAXNET", "SRE"}
        algorithms = ("GLM", "GAM", "GBM", "CTA", "ANN", "FDA", "RF", "SRE", "MAXNET")
        for i, algo in enumerate(algorithms):
            var = tk.BooleanVar(value=algo in defaults)
            self.algorithm_vars[algo] = var
            ttk.Checkbutton(algo_frame, text=algo, variable=var).grid(row=i // 5, column=i % 5, sticky="w", padx=12, pady=4)

        fields = ttk.Frame(tab)
        fields.grid(row=1, column=0, columnspan=4, sticky="ew", pady=12)
        self._row_entry(fields, 0, "样本量策略", "sample_policy", "auto")
        self._row_entry(fields, 1, "交叉验证", "cv_strategy", "auto")
        self._row_entry(fields, 2, "CV重复次数", "cv_repetitions", "3")
        self._row_entry(fields, 3, "训练比例", "cv_training_percent", "80")
        self._row_entry(fields, 4, "伪缺失重复次数", "pa_repetitions", "3")
        self._row_entry(fields, 5, "每次伪缺失数量", "pa_absences", "1000")
        self._row_entry(fields, 6, "TSS集成阈值", "ensemble_tss", "0.6")
        self._row_entry(fields, 7, "CPU核心数", "cpu", "1")
        self._row_entry(fields, 8, "随机种子", "seed", "123")
        ttk.Checkbutton(
            tab,
            text="允许2–4个独立点生成探索图（2点为环境相似性图，3–4点为极小样本预测）",
            variable=self._bool_v("allow_tiny_sample", False),
        ).grid(row=2, column=0, columnspan=4, sticky="w", pady=(0, 6))
        ttk.Label(
            tab,
            text="2点模式不拟合SDM，只计算与两个采集点的环境相似度；3–4点模式仅使用 MAXNET/SRE。两种模式最多使用2个变量，并写入醒目警告。",
            foreground="#9a3412",
            wraplength=850,
        ).grid(row=3, column=0, columnspan=4, sticky="w")

    def _build_run_tab(self) -> None:
        tab = self.run_tab
        self._row_entry(tab, 0, "结果输出目录", "output_dir", browse="dir")
        controls = ttk.Frame(tab)
        controls.grid(row=1, column=0, columnspan=3, sticky="w", pady=8)
        self.run_button = ttk.Button(controls, text="开始建模", command=self._start_run)
        self.run_button.pack(side="left")
        self.cancel_button = ttk.Button(controls, text="停止", command=self._cancel_run, state="disabled")
        self.cancel_button.pack(side="left", padx=8)
        ttk.Button(controls, text="保存配置", command=self._save_config_dialog).pack(side="left", padx=8)
        ttk.Button(controls, text="加载配置", command=self._load_config_dialog).pack(side="left")

        self.log_text = tk.Text(tab, height=28, wrap="word", font=("Consolas", 9), state="disabled")
        self.log_text.grid(row=2, column=0, columnspan=3, sticky="nsew", pady=8)
        scrollbar = ttk.Scrollbar(tab, command=self.log_text.yview)
        scrollbar.grid(row=2, column=3, sticky="ns")
        self.log_text.configure(yscrollcommand=scrollbar.set)
        tab.rowconfigure(2, weight=1)
        tab.columnconfigure(1, weight=1)

    def _update_mode_help(self) -> None:
        mode = str(self.variables["table_mode"].get())
        messages = {
            "single": "单物种：一张表对应一个物种；响应列为空时所有记录视为出现点。",
            "long": "长表：物种名称保存在同一列中，软件会按物种名称自动批量运行。",
            "wide": "宽表：除经纬度外，每个0/1物种列代表一个物种；适合系统样方调查。响应列和物种名称列将被忽略。",
        }
        self.mode_help.configure(text=messages[mode])

    def _choose_file(self, key: str) -> None:
        path = filedialog.askopenfilename(filetypes=[("CSV files", "*.csv"), ("All files", "*.*")])
        if path:
            self.variables[key].set(path)
            if key == "occurrence_file":
                self._inspect_csv(show_errors=False)

    def _choose_dir(self, key: str) -> None:
        path = filedialog.askdirectory()
        if path:
            self.variables[key].set(path)

    def _inspect_csv(self, show_errors: bool = True) -> None:
        path = Path(str(self.variables["occurrence_file"].get()))
        if not path.exists():
            if show_errors:
                messagebox.showerror(APP_NAME, "请先选择存在的 CSV 文件。")
            return
        try:
            with path.open("r", encoding="utf-8-sig", newline="") as handle:
                sample = handle.read(8192)
                dialect = csv.Sniffer().sniff(sample, delimiters=",;\t")
                handle.seek(0)
                reader = csv.reader(handle, dialect)
                header = next(reader)
                rows = sum(1 for _ in reader)
            self.csv_info.configure(text=f"{rows} 行；列：{', '.join(header)}")
            normalized = {name.strip().lower(): name for name in header}
            candidates = {
                "lon_col": ("lon", "long", "longitude", "x", "经度"),
                "lat_col": ("lat", "latitude", "y", "纬度"),
                "response_col": ("presence", "response", "occurrence", "pa", "出现", "是否出现"),
                "species_col": ("species", "scientific_name", "taxon", "物种", "物种名"),
            }
            detected = []
            for key, aliases in candidates.items():
                match = next((normalized[a] for a in aliases if a in normalized), None)
                if match:
                    self.variables[key].set(match)
                    detected.append(f"{key}={match}")
            if detected:
                self._append_log("自动识别列名：" + ", ".join(detected) + "\n")
        except Exception as exc:
            if show_errors:
                messagebox.showerror(APP_NAME, f"读取 CSV 失败：\n{exc}")

    def _config(self) -> dict:
        def number(name: str, cast):
            return cast(str(self.variables[name].get()).strip())

        return {
            "schema_version": 2,
            "occurrence_file": str(self.variables["occurrence_file"].get()).strip(),
            "table_mode": str(self.variables["table_mode"].get()),
            "lon_col": str(self.variables["lon_col"].get()).strip(),
            "lat_col": str(self.variables["lat_col"].get()).strip(),
            "single_species": str(self.variables["single_species"].get()).strip(),
            "species_col": str(self.variables["species_col"].get()).strip(),
            "response_col": str(self.variables["response_col"].get()).strip(),
            "observation_type": str(self.variables["observation_type"].get()),
            "environment_dir": str(self.variables["environment_dir"].get()).strip(),
            "selected_variables": [x.strip() for x in str(self.variables["selected_variables"].get()).split(",") if x.strip()],
            "correlation_threshold": number("correlation_threshold", float),
            "max_variables": number("max_variables", int),
            "algorithms": [name for name, var in self.algorithm_vars.items() if var.get()],
            "sample_policy": str(self.variables["sample_policy"].get()).strip(),
            "allow_tiny_sample": bool(self.variables["allow_tiny_sample"].get()),
            "cv_strategy": str(self.variables["cv_strategy"].get()).strip(),
            "cv_repetitions": number("cv_repetitions", int),
            "cv_training_percent": number("cv_training_percent", int),
            "pa_repetitions": number("pa_repetitions", int),
            "pa_absences": number("pa_absences", int),
            "ensemble_tss": number("ensemble_tss", float),
            "cpu": number("cpu", int),
            "seed": number("seed", int),
            "output_dir": str(self.variables["output_dir"].get()).strip(),
        }

    def _validate_config(self, config: dict) -> None:
        if not Path(config["occurrence_file"]).is_file():
            raise ValueError("物种数据 CSV 不存在。")
        if not Path(config["environment_dir"]).is_dir():
            raise ValueError("环境栅格目录不存在。")
        if not config["output_dir"]:
            raise ValueError("请选择结果输出目录。")
        if not config["algorithms"]:
            raise ValueError("至少选择一个算法。")
        if not 0 < config["correlation_threshold"] < 1:
            raise ValueError("相关性阈值必须在0到1之间。")
        if not 50 <= config["cv_training_percent"] <= 95:
            raise ValueError("训练比例必须在50到95之间。")

    def _save_config_dialog(self) -> None:
        try:
            config = self._config()
        except Exception as exc:
            messagebox.showerror(APP_NAME, f"参数格式错误：{exc}")
            return
        path = filedialog.asksaveasfilename(defaultextension=".json", filetypes=[("JSON", "*.json")])
        if path:
            Path(path).write_text(json.dumps(config, ensure_ascii=False, indent=2), encoding="utf-8")

    def _load_config_dialog(self) -> None:
        path = filedialog.askopenfilename(filetypes=[("JSON", "*.json")])
        if not path:
            return
        try:
            config = json.loads(Path(path).read_text(encoding="utf-8"))
            for key, var in self.variables.items():
                if key in config:
                    value = config[key]
                    var.set(", ".join(value) if isinstance(value, list) else str(value))
            for name, var in self.algorithm_vars.items():
                var.set(name in config.get("algorithms", []))
            self._update_mode_help()
        except Exception as exc:
            messagebox.showerror(APP_NAME, f"加载配置失败：{exc}")

    def _start_run(self) -> None:
        if self.process is not None:
            return
        try:
            config = self._config()
            self._validate_config(config)
        except Exception as exc:
            messagebox.showerror(APP_NAME, str(exc))
            return

        if config["allow_tiny_sample"]:
            proceed = messagebox.askyesno(
                APP_NAME,
                "极小样本模式只能生成探索性图，不能提供可靠的AUC/TSS验证。"
                "其中2点结果只是环境相似性图，不是物种分布模型预测，也不能替代补充采样。\n\n是否确认继续？",
            )
            if not proceed:
                return

        rscript = find_rscript()
        if not rscript:
            messagebox.showerror(APP_NAME, "找不到内置 Rscript。请重新安装完整便携版。")
            return
        output_dir = Path(config["output_dir"])
        output_dir.mkdir(parents=True, exist_ok=True)
        config_path = output_dir / "biomodstudio_job.json"
        config_path.write_text(json.dumps(config, ensure_ascii=False, indent=2), encoding="utf-8")
        backend = bundled_path("backend", "run_biomod2.R")

        self.run_button.configure(state="disabled")
        self.cancel_button.configure(state="normal")
        self.progress.start(12)
        self.status_var.set("正在运行…")
        self._append_log(f"R runtime: {rscript}\n配置: {config_path}\n")

        env = os.environ.copy()
        for locale_key in ("LANG", "LC_ALL", "LC_CTYPE"):
            if env.get(locale_key, "").upper() == "C.UTF-8":
                env.pop(locale_key, None)
        portable_library = app_root() / "runtime" / "R-library"
        if portable_library.exists():
            env["R_LIBS_USER"] = str(portable_library)
        env["BIOMOD_STUDIO_ROOT"] = str(app_root())
        creationflags = getattr(subprocess, "CREATE_NO_WINDOW", 0)
        thread = threading.Thread(
            target=self._run_worker,
            args=([str(rscript), "--vanilla", str(backend), str(config_path)], env, creationflags),
            daemon=True,
        )
        thread.start()

    def _run_worker(self, command: list[str], env: dict[str, str], creationflags: int) -> None:
        try:
            self.process = subprocess.Popen(
                command,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                text=True,
                encoding="utf-8",
                errors="replace",
                env=env,
                creationflags=creationflags,
            )
            assert self.process.stdout is not None
            for line in self.process.stdout:
                self.log_queue.put(line)
            code = self.process.wait()
            self.log_queue.put(f"\n[BiomodStudio] 进程结束，退出码 {code}\n")
            self.log_queue.put("__DONE_OK__" if code == 0 else "__DONE_ERROR__")
        except Exception as exc:
            self.log_queue.put(f"\n启动失败：{exc}\n__DONE_ERROR__")
        finally:
            self.process = None

    def _cancel_run(self) -> None:
        if self.process is not None:
            self.process.terminate()
            self._append_log("\n用户请求停止任务。\n")

    def _drain_log_queue(self) -> None:
        try:
            while True:
                item = self.log_queue.get_nowait()
                if item == "__DONE_OK__":
                    self._finish_run(True)
                elif item == "__DONE_ERROR__":
                    self._finish_run(False)
                else:
                    self._append_log(item)
        except queue.Empty:
            pass
        self.after(150, self._drain_log_queue)

    def _append_log(self, text: str) -> None:
        self.log_text.configure(state="normal")
        self.log_text.insert("end", text)
        self.log_text.see("end")
        self.log_text.configure(state="disabled")

    def _finish_run(self, ok: bool) -> None:
        self.progress.stop()
        self.run_button.configure(state="normal")
        self.cancel_button.configure(state="disabled")
        self.status_var.set("完成" if ok else "失败，请查看日志")
        if ok:
            messagebox.showinfo(APP_NAME, "任务运行完成。结果已写入输出目录。")


if __name__ == "__main__":
    BiomodStudioApp().mainloop()
