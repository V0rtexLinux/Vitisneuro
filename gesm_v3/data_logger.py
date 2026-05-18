"""
G.E.S.M. v3.0 — Logger de Dados com Pandas
Registra todas as leituras de sensores e eventos em CSV e HDF5.
Gera gráficos automaticamente com Matplotlib e Seaborn.
"""

import time
import logging
from pathlib import Path
from datetime import datetime
from typing import Optional

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")   # Backend sem display — roda headless no RPi
import matplotlib.pyplot as plt
import matplotlib.dates as mdates
import seaborn as sns
from loguru import logger

LOG_BASE = Path("/home/pi/gesm/logs")
DATA_DIR = LOG_BASE / "data"
PLOT_DIR = LOG_BASE / "plots"
DATA_DIR.mkdir(parents=True, exist_ok=True)
PLOT_DIR.mkdir(parents=True, exist_ok=True)

log = logging.getLogger("gesm.data_logger")

# Estilo global dos gráficos
sns.set_theme(style="darkgrid", palette="muted")
plt.rcParams.update({
    "figure.facecolor": "#1a1a2e",
    "axes.facecolor":   "#16213e",
    "text.color":       "#e0e0e0",
    "axes.labelcolor":  "#e0e0e0",
    "xtick.color":      "#e0e0e0",
    "ytick.color":      "#e0e0e0",
    "grid.color":       "#0f3460",
    "figure.dpi":       150,
})


class DataLogger:
    """
    Registra eventos e leituras do biorreator em tempo real.
    Persiste em CSV (leitura fácil) e HDF5 (queries rápidas em séries longas).
    """

    COLUMNS_SENSORS = ["timestamp", "ph", "o2_mg_l", "temp_c", "od600",
                       "cooler_on", "heater_on", "base_pump_on", "mode"]

    COLUMNS_SYNTHESIS = ["timestamp", "base_index", "total_bases", "nucleotide",
                         "step", "coupling_prob", "gc_content", "elapsed_s"]

    COLUMNS_EVENTS = ["timestamp", "level", "module", "message"]

    def __init__(self, session_id: Optional[str] = None):
        if session_id is None:
            session_id = datetime.now().strftime("%Y%m%d_%H%M%S")
        self.session_id = session_id

        self._csv_sensors   = DATA_DIR / f"{session_id}_sensors.csv"
        self._csv_synthesis = DATA_DIR / f"{session_id}_synthesis.csv"
        self._csv_events    = DATA_DIR / f"{session_id}_events.csv"
        self._hdf5_path     = DATA_DIR / f"{session_id}.h5"

        # DataFrames em memória — flush periódico para disco
        self._df_sensors:   list[dict] = []
        self._df_synthesis: list[dict] = []
        self._df_events:    list[dict] = []

        self._flush_every  = 60   # linhas acumuladas antes de flush
        self._start_time   = time.monotonic()

        logger.info(f"DataLogger iniciado. Sessão: {session_id}")

    # ──────────────────────────────────────────
    # Registro de sensores
    # ──────────────────────────────────────────

    def log_sensors(self, ph: float, o2: float, temp: float, od600: float,
                    cooler: bool, heater: bool, base_pump: bool, mode: str):
        row = {
            "timestamp":    datetime.now().isoformat(timespec="milliseconds"),
            "ph":           ph,
            "o2_mg_l":      o2,
            "temp_c":       temp,
            "od600":        od600,
            "cooler_on":    int(cooler),
            "heater_on":    int(heater),
            "base_pump_on": int(base_pump),
            "mode":         mode,
        }
        self._df_sensors.append(row)
        if len(self._df_sensors) >= self._flush_every:
            self._flush_sensors()

    # ──────────────────────────────────────────
    # Registro de síntese
    # ──────────────────────────────────────────

    def log_synthesis_step(self, base_index: int, total_bases: int,
                           nucleotide: str, step: str,
                           coupling_prob: float, gc_content: float):
        row = {
            "timestamp":     datetime.now().isoformat(timespec="milliseconds"),
            "base_index":    base_index,
            "total_bases":   total_bases,
            "nucleotide":    nucleotide,
            "step":          step,
            "coupling_prob": coupling_prob,
            "gc_content":    gc_content,
            "elapsed_s":     round(time.monotonic() - self._start_time, 2),
        }
        self._df_synthesis.append(row)
        if len(self._df_synthesis) >= self._flush_every:
            self._flush_synthesis()

    # ──────────────────────────────────────────
    # Registro de eventos
    # ──────────────────────────────────────────

    def log_event(self, level: str, module: str, message: str):
        row = {
            "timestamp": datetime.now().isoformat(timespec="milliseconds"),
            "level":     level,
            "module":    module,
            "message":   message,
        }
        self._df_events.append(row)
        if len(self._df_events) >= self._flush_every:
            self._flush_events()

    # ──────────────────────────────────────────
    # Flush para disco
    # ──────────────────────────────────────────

    def _flush_sensors(self):
        if not self._df_sensors:
            return
        df = pd.DataFrame(self._df_sensors, columns=self.COLUMNS_SENSORS)
        df.to_csv(self._csv_sensors, mode="a",
                  header=not self._csv_sensors.exists(), index=False)
        self._df_sensors.clear()
        log.debug("Sensores: flush CSV")

    def _flush_synthesis(self):
        if not self._df_synthesis:
            return
        df = pd.DataFrame(self._df_synthesis, columns=self.COLUMNS_SYNTHESIS)
        df.to_csv(self._csv_synthesis, mode="a",
                  header=not self._csv_synthesis.exists(), index=False)
        self._df_synthesis.clear()
        log.debug("Síntese: flush CSV")

    def _flush_events(self):
        if not self._df_events:
            return
        df = pd.DataFrame(self._df_events, columns=self.COLUMNS_EVENTS)
        df.to_csv(self._csv_events, mode="a",
                  header=not self._csv_events.exists(), index=False)
        self._df_events.clear()

    def flush_all(self):
        """Força escrita de todos os buffers pendentes."""
        self._flush_sensors()
        self._flush_synthesis()
        self._flush_events()
        logger.info("DataLogger: flush completo")

    # ──────────────────────────────────────────
    # Relatórios estatísticos
    # ──────────────────────────────────────────

    def sensor_statistics(self) -> Optional[pd.DataFrame]:
        """Retorna estatísticas descritivas dos dados de sensores da sessão."""
        if not self._csv_sensors.exists():
            return None
        df = pd.read_csv(self._csv_sensors, parse_dates=["timestamp"])
        numeric = df.select_dtypes(include=[np.number])
        stats = numeric.describe().round(4)
        logger.info(f"Estatísticas dos sensores calculadas ({len(df)} leituras)")
        return stats

    def synthesis_efficiency_report(self) -> Optional[dict]:
        """
        Calcula eficiência de acoplamento por nucleotídeo e por etapa.
        Identifica posições problemáticas (coupling_prob < 0.80).
        """
        if not self._csv_synthesis.exists():
            return None

        df = pd.read_csv(self._csv_synthesis, parse_dates=["timestamp"])

        by_nucleotide = df.groupby("nucleotide")["coupling_prob"].agg(
            ["mean", "std", "min", "count"]
        ).round(4).to_dict()

        low_coupling = df[df["coupling_prob"] < 0.80]

        report = {
            "total_bases":           len(df["base_index"].unique()),
            "mean_coupling_prob":    round(float(df["coupling_prob"].mean()), 4),
            "coupling_by_nucleotide": by_nucleotide,
            "low_coupling_positions": low_coupling["base_index"].tolist(),
            "low_coupling_count":    len(low_coupling),
            "synthesis_rate_bpm":    self._calc_synthesis_rate(df),
        }
        return report

    def _calc_synthesis_rate(self, df: pd.DataFrame) -> float:
        """Calcula taxa de síntese em bases por minuto."""
        if len(df) < 2:
            return 0.0
        elapsed_min = (df["elapsed_s"].max() - df["elapsed_s"].min()) / 60.0
        if elapsed_min < 0.001:
            return 0.0
        return round(len(df) / elapsed_min, 2)

    # ──────────────────────────────────────────
    # Geração de gráficos (Matplotlib + Seaborn)
    # ──────────────────────────────────────────

    def plot_sensor_timeseries(self) -> Optional[Path]:
        """
        Gera gráfico de série temporal com 4 subplots:
        pH, O2, Temperatura, OD600 com linha de trigger.
        """
        if not self._csv_sensors.exists():
            logger.warning("Nenhum dado de sensores para plotar")
            return None

        df = pd.read_csv(self._csv_sensors, parse_dates=["timestamp"])
        if len(df) < 5:
            return None

        fig, axes = plt.subplots(4, 1, figsize=(12, 10), sharex=True)
        fig.suptitle(f"G.E.S.M. v3.0 — Sessão {self.session_id}", fontsize=13, color="white")

        params = [
            ("ph",      "pH",        "#4fc3f7", (5.5, 8.5),  None),
            ("o2_mg_l", "O₂ (mg/L)", "#81c784", (0, 20),     None),
            ("temp_c",  "Temp (°C)", "#ff8a65", (0, 45),      None),
            ("od600",   "OD600",     "#ce93d8", (0, 2.5),     1.2),
        ]

        for ax, (col, label, color, ylim, trigger) in zip(axes, params):
            if col not in df.columns:
                continue
            ax.plot(df["timestamp"], df[col], color=color, linewidth=1.2, label=label)
            ax.set_ylabel(label, fontsize=9)
            ax.set_ylim(ylim)
            ax.legend(loc="upper left", fontsize=8)

            if trigger is not None:
                ax.axhline(y=trigger, color="#ef5350", linestyle="--",
                           linewidth=0.8, label=f"Trigger={trigger}")
                ax.legend(loc="upper left", fontsize=8)

        axes[-1].xaxis.set_major_formatter(mdates.DateFormatter("%H:%M"))
        fig.autofmt_xdate(rotation=30)
        plt.tight_layout()

        out_path = PLOT_DIR / f"{self.session_id}_sensors.png"
        plt.savefig(str(out_path), bbox_inches="tight", facecolor=fig.get_facecolor())
        plt.close(fig)
        logger.success(f"Gráfico de sensores salvo: {out_path}")
        return out_path

    def plot_od600_growth_curve(self) -> Optional[Path]:
        """
        Plota curva de crescimento OD600 com escala log e marcadores de fase.
        """
        if not self._csv_sensors.exists():
            return None

        df = pd.read_csv(self._csv_sensors, parse_dates=["timestamp"])
        od = df["od600"].dropna()
        if len(od) < 10:
            return None

        fig, ax = plt.subplots(figsize=(10, 5))
        fig.patch.set_facecolor("#1a1a2e")
        ax.set_facecolor("#16213e")

        # Eixo Y logarítmico para curva de crescimento
        od_pos = od[od > 0]
        times_pos = df.loc[od_pos.index, "timestamp"]
        ax.semilogy(times_pos, od_pos, color="#ce93d8", linewidth=1.5, label="OD600")
        ax.axhline(y=1.2, color="#ef5350", linestyle="--", linewidth=1.0, label="Trigger (1.2)")

        # Sombras de fases
        ax.set_ylabel("OD600 (escala log)", color="#e0e0e0")
        ax.set_xlabel("Tempo", color="#e0e0e0")
        ax.set_title("Curva de Crescimento Bacteriano — OD600", color="#e0e0e0")
        ax.legend(fontsize=9)
        ax.xaxis.set_major_formatter(mdates.DateFormatter("%H:%M"))
        fig.autofmt_xdate(rotation=30)

        out_path = PLOT_DIR / f"{self.session_id}_growth_curve.png"
        plt.savefig(str(out_path), bbox_inches="tight", facecolor=fig.get_facecolor())
        plt.close(fig)
        logger.success(f"Curva de crescimento salva: {out_path}")
        return out_path

    def plot_coupling_heatmap(self) -> Optional[Path]:
        """
        Gera heatmap da probabilidade de acoplamento ao longo da sequência.
        Visualiza regiões problemáticas de síntese.
        """
        if not self._csv_synthesis.exists():
            return None

        df = pd.read_csv(self._csv_synthesis)
        if len(df) < 4:
            return None

        # Agrupa por posição e pivota por etapa
        pivot = df.pivot_table(
            index="base_index",
            columns="step",
            values="coupling_prob",
            aggfunc="mean"
        )

        fig, ax = plt.subplots(figsize=(14, 4))
        fig.patch.set_facecolor("#1a1a2e")

        sns.heatmap(
            pivot.T,
            ax=ax,
            cmap="RdYlGn",
            vmin=0.5, vmax=1.0,
            linewidths=0,
            cbar_kws={"label": "P(acoplamento)"},
        )
        ax.set_title("Mapa de Eficiência de Síntese por Posição", color="#e0e0e0", fontsize=11)
        ax.set_xlabel("Posição na sequência (bp)", color="#e0e0e0")

        out_path = PLOT_DIR / f"{self.session_id}_coupling_heatmap.png"
        plt.savefig(str(out_path), bbox_inches="tight", facecolor=fig.get_facecolor())
        plt.close(fig)
        logger.success(f"Heatmap de acoplamento salvo: {out_path}")
        return out_path

    def plot_gc_sliding_window(self, sequence: str, window: int = 100) -> Optional[Path]:
        """
        Plota GC content em janela deslizante ao longo da sequência.
        Destaca regiões abaixo do threshold de síntese.
        """
        from bioinformatics import gc_sliding_window

        gc_arr = gc_sliding_window(sequence, window)
        positions = np.arange(len(gc_arr))

        fig, ax = plt.subplots(figsize=(14, 4))
        fig.patch.set_facecolor("#1a1a2e")
        ax.set_facecolor("#16213e")

        ax.fill_between(positions, gc_arr, alpha=0.4, color="#4fc3f7")
        ax.plot(positions, gc_arr, color="#4fc3f7", linewidth=0.8)
        ax.axhline(y=40.0, color="#ef5350", linestyle="--", linewidth=1.0, label="GC min (40%)")
        ax.axhline(y=70.0, color="#ff8a65", linestyle="--", linewidth=1.0, label="GC max (70%)")
        ax.set_ylim(0, 100)
        ax.set_ylabel("GC Content (%)", color="#e0e0e0")
        ax.set_xlabel("Posição (bp)", color="#e0e0e0")
        ax.set_title(f"GC Content — Janela {window} bp", color="#e0e0e0")
        ax.legend(fontsize=9)

        out_path = PLOT_DIR / f"{self.session_id}_gc_content.png"
        plt.savefig(str(out_path), bbox_inches="tight", facecolor=fig.get_facecolor())
        plt.close(fig)
        logger.success(f"GC plot salvo: {out_path}")
        return out_path

    def export_hdf5(self):
        """Exporta todos os DataFrames para HDF5 (consultas rápidas em séries longas)."""
        self.flush_all()
        with pd.HDFStore(str(self._hdf5_path), mode="w", complevel=9, complib="blosc") as store:
            if self._csv_sensors.exists():
                store.put("sensors", pd.read_csv(self._csv_sensors), format="table")
            if self._csv_synthesis.exists():
                store.put("synthesis", pd.read_csv(self._csv_synthesis), format="table")
            if self._csv_events.exists():
                store.put("events", pd.read_csv(self._csv_events), format="table")
        logger.success(f"HDF5 exportado: {self._hdf5_path}")
        return self._hdf5_path
