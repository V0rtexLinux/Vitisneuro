"""
G.E.S.M. v3.0 — Motor de Machine Learning (TensorFlow real)
Dois modelos treinados:
  1. SynthesisQualityModel  — prevê taxa de acoplamento por nucleotídeo
  2. CultivationAnomalyModel — detecta anomalias nos sensores via autoencoder
"""

import os
import logging
import numpy as np
from pathlib import Path
from typing import Optional

import tensorflow as tf
from tensorflow import keras
from tensorflow.keras import layers
from sklearn.preprocessing import MinMaxScaler
from sklearn.model_selection import train_test_split
import joblib
from tqdm import tqdm
from loguru import logger

import config

log = logging.getLogger("gesm.ml")

# Desativa logs verbosos do TF
os.environ.setdefault("TF_CPP_MIN_LOG_LEVEL", "2")

MODEL_DIR = Path("/home/pi/gesm/models")
MODEL_DIR.mkdir(parents=True, exist_ok=True)


# ──────────────────────────────────────────────
# Feature extraction de sequência de DNA
# ──────────────────────────────────────────────

NUCLEOTIDE_MAP = {"A": 0, "T": 1, "C": 2, "G": 3}
DINUC = [a + b for a in "ATCG" for b in "ATCG"]  # 16 dinucleotídeos
TRINUC = [a + b + c for a in "ATCG" for b in "ATCG" for c in "ATCG"]  # 64 trinucleotídeos


def extract_features(sequence: str, window_size: int = 20) -> np.ndarray:
    """
    Extrai vetor de features de uma janela de sequência de DNA.
    Features (total = 4 + 16 + 64 + 4 = 88 por janela):
      - Frequência mononucleotídica (4)
      - Frequência dinucleotídica  (16)
      - Frequência trinucleotídica (64)
      - GC content, AT skew, CG skew, running GC std (4)
    """
    seq = sequence.upper()[:window_size].ljust(window_size, "A")
    n = len(seq)
    feats = []

    # Mononucleotídeos
    for nuc in "ATCG":
        feats.append(seq.count(nuc) / n)

    # Dinucleotídeos
    for di in DINUC:
        count = sum(1 for i in range(n - 1) if seq[i:i+2] == di)
        feats.append(count / max(n - 1, 1))

    # Trinucleotídeos
    for tri in TRINUC:
        count = sum(1 for i in range(n - 2) if seq[i:i+3] == tri)
        feats.append(count / max(n - 2, 1))

    # GC content
    gc = (seq.count("G") + seq.count("C")) / n
    feats.append(gc)

    # AT skew = (A - T) / (A + T)
    a, t = seq.count("A"), seq.count("T")
    feats.append((a - t) / max(a + t, 1))

    # GC skew = (G - C) / (G + C)
    g, c = seq.count("G"), seq.count("C")
    feats.append((g - c) / max(g + c, 1))

    # Running GC std (variabilidade interna)
    gc_run = np.array([1 if b in "GC" else 0 for b in seq], dtype=float)
    feats.append(float(np.std(gc_run)))

    return np.array(feats, dtype=np.float32)


def encode_sequence_sliding(sequence: str, window: int = 20, step: int = 1) -> np.ndarray:
    """
    Codifica a sequência inteira em matriz de features via janela deslizante.
    Shape de saída: (n_windows, n_features)
    """
    feats = []
    seq = sequence.upper()
    positions = range(0, len(seq) - window + 1, step)

    for i in tqdm(positions, desc="Encoding sequence", unit="win", leave=False):
        feats.append(extract_features(seq[i:i + window], window))

    return np.array(feats, dtype=np.float32)


# ──────────────────────────────────────────────
# 1. Modelo de Qualidade de Síntese
# ──────────────────────────────────────────────

class SynthesisQualityModel:
    """
    Rede neural que prevê a probabilidade de acoplamento bem-sucedido
    para cada nucleotídeo dado o contexto de sequência ao redor dele.

    Input:  vetor de features (88,) do contexto ±10 nt
    Output: probabilidade [0, 1] de acoplamento eficiente
            (> 0.85 = normal | 0.70-0.85 = atenção | < 0.70 = risco)
    """

    MODEL_PATH   = MODEL_DIR / "synthesis_quality.keras"
    SCALER_PATH  = MODEL_DIR / "synthesis_scaler.pkl"
    N_FEATURES   = 88
    WINDOW_SIZE  = 20

    def __init__(self):
        self._model: Optional[keras.Model] = None
        self._scaler: Optional[MinMaxScaler] = None
        self._loaded = False

        if self.MODEL_PATH.exists() and self.SCALER_PATH.exists():
            self.load()
        else:
            logger.warning("Modelo de síntese não encontrado. Treinando modelo inicial...")
            self._train_initial_model()

    def _build_model(self) -> keras.Model:
        """Rede densa com dropout e batch normalization."""
        inputs = keras.Input(shape=(self.N_FEATURES,), name="sequence_features")
        x = layers.Dense(256, activation="relu")(inputs)
        x = layers.BatchNormalization()(x)
        x = layers.Dropout(0.3)(x)
        x = layers.Dense(128, activation="relu")(x)
        x = layers.BatchNormalization()(x)
        x = layers.Dropout(0.2)(x)
        x = layers.Dense(64, activation="relu")(x)
        x = layers.Dense(32, activation="relu")(x)
        outputs = layers.Dense(1, activation="sigmoid", name="coupling_prob")(x)

        model = keras.Model(inputs, outputs)
        model.compile(
            optimizer=keras.optimizers.Adam(learning_rate=1e-3),
            loss="binary_crossentropy",
            metrics=["accuracy", keras.metrics.AUC(name="auc")],
        )
        return model

    def _train_initial_model(self):
        """
        Treina modelo inicial com dados sintéticos baseados em regras bioquímicas conhecidas:
        - GC alto → acoplamento mais difícil (tendência a estrutura secundária)
        - Homopolímeros → reduzem eficiência
        - Contexto equilibrado → alta eficiência
        Dados reais devem ser adicionados via fine_tune() após coleta experimental.
        """
        logger.info("Gerando dataset de treinamento sintético (100k amostras)...")
        np.random.seed(42)
        n_samples = 100_000

        X_list, y_list = [], []
        nucleotides = list("ATCG")

        for _ in tqdm(range(n_samples), desc="Gerando amostras", unit="sample"):
            gc_bias = np.random.choice([0.3, 0.5, 0.7], p=[0.3, 0.5, 0.2])
            probs = [
                (1 - gc_bias) / 2,   # A
                (1 - gc_bias) / 2,   # T
                gc_bias / 2,         # C
                gc_bias / 2,         # G
            ]
            seq = "".join(np.random.choice(nucleotides, size=self.WINDOW_SIZE, p=probs))
            feat = extract_features(seq, self.WINDOW_SIZE)

            # Label baseado em regras bioquímicas reais
            gc = feat[2] + feat[3]  # C + G frações
            # Penalidade por homopolímero
            max_run = max(
                sum(1 for c in seq if c == nuc)
                for nuc in "ATCG"
            ) / self.WINDOW_SIZE
            coupling_prob = 0.95 - 0.3 * abs(gc - 0.5) - 0.4 * max(0, max_run - 0.3)
            coupling_prob = float(np.clip(coupling_prob + np.random.normal(0, 0.05), 0, 1))
            label = 1 if coupling_prob > 0.80 else 0

            X_list.append(feat)
            y_list.append(label)

        X = np.array(X_list, dtype=np.float32)
        y = np.array(y_list, dtype=np.float32)

        self._scaler = MinMaxScaler()
        X_scaled = self._scaler.fit_transform(X)

        X_train, X_val, y_train, y_val = train_test_split(X_scaled, y, test_size=0.2, random_state=42)

        self._model = self._build_model()

        callbacks = [
            keras.callbacks.EarlyStopping(patience=5, restore_best_weights=True),
            keras.callbacks.ReduceLROnPlateau(patience=3, factor=0.5),
        ]

        logger.info("Treinando SynthesisQualityModel...")
        self._model.fit(
            X_train, y_train,
            epochs=50,
            batch_size=512,
            validation_data=(X_val, y_val),
            callbacks=callbacks,
            verbose=1,
        )
        self.save()
        self._loaded = True

    def predict_coupling_probability(self, sequence_context: str) -> float:
        """
        Prevê probabilidade de acoplamento eficiente para o contexto dado.
        Retorna float [0, 1].
        """
        feat = extract_features(sequence_context, self.WINDOW_SIZE).reshape(1, -1)
        feat_scaled = self._scaler.transform(feat)
        prob = float(self._model.predict(feat_scaled, verbose=0)[0][0])
        log.debug("Coupling probability: %.3f (context='%s...')", prob, sequence_context[:8])
        return round(prob, 4)

    def predict_batch(self, sequences: list[str]) -> np.ndarray:
        """Prevê probabilidades para um lote de sequências (mais eficiente)."""
        feats = np.array([extract_features(s, self.WINDOW_SIZE) for s in sequences])
        feats_scaled = self._scaler.transform(feats)
        probs = self._model.predict(feats_scaled, verbose=0).flatten()
        return probs

    def fine_tune(self, X_real: np.ndarray, y_real: np.ndarray, epochs: int = 10):
        """
        Fine-tuning com dados reais coletados da máquina.
        X_real: matriz (n, 88) de features
        y_real: vetor (n,) de labels 0/1 (falha/sucesso de acoplamento)
        """
        X_scaled = self._scaler.transform(X_real)
        self._model.fit(
            X_scaled, y_real,
            epochs=epochs,
            batch_size=64,
            validation_split=0.1,
            verbose=1,
        )
        self.save()
        logger.success("Fine-tuning concluído com dados reais.")

    def save(self):
        self._model.save(str(self.MODEL_PATH))
        joblib.dump(self._scaler, str(self.SCALER_PATH))
        logger.info(f"Modelo salvo em {self.MODEL_PATH}")

    def load(self):
        self._model  = keras.models.load_model(str(self.MODEL_PATH))
        self._scaler = joblib.load(str(self.SCALER_PATH))
        self._loaded = True
        logger.info(f"Modelo carregado de {self.MODEL_PATH}")


# ──────────────────────────────────────────────
# 2. Autoencoder de Anomalia nos Sensores
# ──────────────────────────────────────────────

class CultivationAnomalyDetector:
    """
    Autoencoder para detecção de anomalias nos sensores do biorreator.
    Treinado com dados de cultivo normal. Anomalia = erro de reconstrução alto.

    Input:  janela temporal de 30 leituras × 4 sensores (pH, O2, temp, OD600)
    Output: erro de reconstrução MSE → se > threshold: ALERTA
    """

    MODEL_PATH   = MODEL_DIR / "anomaly_autoencoder.keras"
    SCALER_PATH  = MODEL_DIR / "anomaly_scaler.pkl"
    WINDOW       = 30    # leituras por janela
    N_SENSORS    = 4     # pH, O2, temp, OD600
    THRESHOLD    = 0.05  # MSE acima disso = anomalia

    def __init__(self):
        self._model: Optional[keras.Model] = None
        self._scaler: Optional[MinMaxScaler] = None

        if self.MODEL_PATH.exists():
            self.load()
        else:
            logger.warning("Autoencoder não encontrado. Treinando modelo inicial...")
            self._train_initial()

    def _build_autoencoder(self) -> keras.Model:
        n_in = self.WINDOW * self.N_SENSORS
        inputs = keras.Input(shape=(n_in,))
        # Encoder
        x = layers.Dense(64, activation="relu")(inputs)
        x = layers.Dense(32, activation="relu")(x)
        encoded = layers.Dense(16, activation="relu", name="latent")(x)
        # Decoder
        x = layers.Dense(32, activation="relu")(encoded)
        x = layers.Dense(64, activation="relu")(x)
        decoded = layers.Dense(n_in, activation="sigmoid")(x)

        model = keras.Model(inputs, decoded)
        model.compile(optimizer="adam", loss="mse")
        return model

    def _train_initial(self):
        """Treina autoencoder com dados sintéticos de cultivo normal."""
        logger.info("Gerando dados normais de cultivo (50k janelas)...")
        np.random.seed(0)
        n = 50_000
        # Simulação de cultivo normal com curva logística de OD600
        t = np.linspace(0, 10, self.WINDOW)
        samples = []
        for _ in tqdm(range(n), desc="Gerando janelas", unit="win"):
            od_base  = np.random.uniform(0.05, 1.0)
            # pH: oscilação levemente ácida com o crescimento
            ph   = np.random.normal(7.2, 0.05, self.WINDOW) - 0.1 * od_base
            o2   = np.random.normal(8.0, 0.3, self.WINDOW) - 0.5 * od_base
            temp = np.random.normal(33.5, 0.2, self.WINDOW)
            od   = od_base + np.cumsum(np.random.normal(0.001, 0.002, self.WINDOW))
            od   = np.clip(od, 0, 2)
            window = np.column_stack([ph, o2, temp, od]).flatten()
            samples.append(window)

        X = np.array(samples, dtype=np.float32)
        self._scaler = MinMaxScaler()
        X_scaled = self._scaler.fit_transform(X)

        self._model = self._build_autoencoder()
        self._model.fit(
            X_scaled, X_scaled,
            epochs=30,
            batch_size=256,
            validation_split=0.1,
            callbacks=[keras.callbacks.EarlyStopping(patience=4, restore_best_weights=True)],
            verbose=1,
        )
        self.save()

    def predict_anomaly(self, sensor_window: np.ndarray) -> dict:
        """
        sensor_window: array (30, 4) com [pH, O2, temp, OD600] das últimas 30 leituras.
        Retorna {'anomaly': bool, 'mse': float, 'threshold': float}
        """
        flat = sensor_window.flatten().reshape(1, -1).astype(np.float32)
        flat_scaled = self._scaler.transform(flat)
        reconstructed = self._model.predict(flat_scaled, verbose=0)
        mse = float(np.mean((flat_scaled - reconstructed) ** 2))
        return {
            "anomaly":   mse > self.THRESHOLD,
            "mse":       round(mse, 6),
            "threshold": self.THRESHOLD,
        }

    def save(self):
        self._model.save(str(self.MODEL_PATH))
        joblib.dump(self._scaler, str(self.SCALER_PATH))
        logger.info(f"Autoencoder salvo em {self.MODEL_PATH}")

    def load(self):
        self._model  = keras.models.load_model(str(self.MODEL_PATH))
        self._scaler = joblib.load(str(self.SCALER_PATH))
        logger.info(f"Autoencoder carregado de {self.MODEL_PATH}")
