"""
G.E.S.M. v3.0 — Leitor USB de Sequências de DNA
Monitora dispositivos USB montados no Raspberry Pi e carrega automaticamente
arquivos de sequência (.fasta, .fa, .gb, .gbk, .seq, .ab1, .fastq, etc.)
Usa pyudev para detectar inserção/remoção em tempo real.
Dependências: pyudev, biopython
  pip install pyudev
"""

import os
import shutil
import threading
import logging
from pathlib import Path
from typing import Optional, Callable

import pyudev
from loguru import logger
from Bio import SeqIO

# ──────────────────────────────────────────────
# Extensões suportadas e seus formatos Biopython
# ──────────────────────────────────────────────
SUPPORTED_EXTENSIONS: dict[str, str] = {
    ".fasta":  "fasta",
    ".fa":     "fasta",
    ".fna":    "fasta",
    ".ffn":    "fasta",
    ".faa":    "fasta",
    ".frn":    "fasta",
    ".gb":     "genbank",
    ".gbk":    "genbank",
    ".gbff":   "genbank",
    ".genbank":"genbank",
    ".seq":    "fasta",       # tenta fasta; fallback genbank
    ".ab1":    "abi",         # Sanger sequencing traces
    ".fastq":  "fastq",
    ".fq":     "fastq",
    ".embl":   "embl",
    ".txt":    "fasta",       # alguns exportadores salvam como .txt
}

# Diretório de destino no RPi
SEQUENCE_DEST_DIR = Path("/home/pi/gesm/sequences")
SEQUENCE_DEST_DIR.mkdir(parents=True, exist_ok=True)

# Ponto de montagem USB padrão no Raspberry Pi OS
USB_MOUNT_BASE = Path("/media/pi")

log = logging.getLogger("gesm.usb_loader")


# ──────────────────────────────────────────────
# Validação rápida de arquivo de sequência
# ──────────────────────────────────────────────

def probe_sequence_file(filepath: Path) -> Optional[dict]:
    """
    Tenta ler o arquivo com Biopython para verificar se é um arquivo de
    sequência válido. Retorna metadados ou None se inválido.
    """
    ext  = filepath.suffix.lower()
    fmt  = SUPPORTED_EXTENSIONS.get(ext)
    if fmt is None:
        return None

    formats_to_try = [fmt] if fmt != "fasta" else ["fasta", "genbank"]

    for try_fmt in formats_to_try:
        try:
            records = list(SeqIO.parse(str(filepath), try_fmt))
            if not records:
                continue
            total_bp = sum(len(r.seq) for r in records)
            return {
                "path":        str(filepath),
                "format":      try_fmt,
                "n_records":   len(records),
                "total_bp":    total_bp,
                "first_id":    records[0].id,
                "description": records[0].description[:80],
            }
        except Exception:
            continue

    return None


# ──────────────────────────────────────────────
# Escaneador de dispositivo USB
# ──────────────────────────────────────────────

def scan_usb_device(mount_point: Path) -> list[dict]:
    """
    Percorre recursivamente um ponto de montagem USB procurando arquivos
    de sequência suportados. Valida cada arquivo com Biopython.
    Retorna lista de metadados dos arquivos válidos encontrados.
    """
    found = []
    logger.info(f"Escaneando USB montado em: {mount_point}")

    all_files = list(mount_point.rglob("*"))
    seq_files = [
        f for f in all_files
        if f.is_file() and f.suffix.lower() in SUPPORTED_EXTENSIONS
    ]

    if not seq_files:
        logger.warning(f"Nenhum arquivo de sequência encontrado em {mount_point}")
        return []

    logger.info(f"Arquivos de sequência encontrados: {len(seq_files)}")

    for fpath in seq_files:
        logger.info(f"  Validando: {fpath.name} ({fpath.stat().st_size // 1024} KB)")
        meta = probe_sequence_file(fpath)
        if meta:
            logger.info(
                f"    ✓ {meta['format'].upper()} | {meta['n_records']} seq | "
                f"{meta['total_bp']:,} bp | {meta['first_id']}"
            )
            found.append(meta)
        else:
            logger.warning(f"    ✗ {fpath.name} — não reconhecido ou corrompido")

    return found


# ──────────────────────────────────────────────
# Cópia e conversão para FASTA canônico
# ──────────────────────────────────────────────

def import_sequence_file(src_path: str, fmt: str) -> Path:
    """
    Copia o arquivo de sequência para o diretório de trabalho do G.E.S.M.
    Converte para FASTA canônico se o formato original não for FASTA
    (garante compatibilidade com o pipeline de síntese).
    Retorna o caminho do arquivo FASTA final importado.
    """
    src = Path(src_path)
    dest_fasta = SEQUENCE_DEST_DIR / (src.stem + ".fasta")

    if fmt == "fasta":
        # Cópia direta
        shutil.copy2(str(src), str(dest_fasta))
        logger.info(f"Importado (cópia direta): {dest_fasta}")
    else:
        # Conversão via Biopython
        records = list(SeqIO.parse(str(src), fmt))
        n = SeqIO.write(records, str(dest_fasta), "fasta")
        logger.info(f"Convertido {fmt.upper()} → FASTA: {n} sequências → {dest_fasta}")

    return dest_fasta


def import_all_from_usb(found_files: list[dict]) -> list[Path]:
    """
    Importa todos os arquivos válidos encontrados no USB.
    Retorna lista de caminhos FASTA importados.
    """
    imported = []
    for meta in found_files:
        try:
            dest = import_sequence_file(meta["path"], meta["format"])
            imported.append(dest)
        except Exception as e:
            logger.error(f"Falha ao importar {meta['path']}: {e}")
    return imported


# ──────────────────────────────────────────────
# Monitor USB em tempo real (pyudev)
# ──────────────────────────────────────────────

class USBMonitor:
    """
    Monitora a inserção e remoção de dispositivos USB em tempo real via pyudev.
    Quando um USB é inserido:
      1. Aguarda o sistema montar o dispositivo (até 5s)
      2. Escaneia por arquivos de sequência
      3. Valida com Biopython
      4. Chama on_sequences_found(lista_de_arquivos_importados)
    """

    MOUNT_WAIT_S = 5.0    # Tempo para o OS montar o dispositivo
    POLL_STEP_S  = 0.5

    def __init__(self,
                 on_sequences_found: Optional[Callable[[list[Path]], None]] = None,
                 on_usb_removed: Optional[Callable[[], None]] = None):
        self._on_found   = on_sequences_found
        self._on_removed = on_usb_removed
        self._running    = False
        self._thread:    Optional[threading.Thread] = None
        self._context    = pyudev.Context()
        self._monitor    = pyudev.Monitor.from_netlink(self._context)
        self._monitor.filter_by(subsystem="block", device_type="partition")
        self._current_mount: Optional[Path] = None

    def start(self):
        """Inicia o monitor em thread separada."""
        self._running = True
        self._thread  = threading.Thread(
            target=self._run,
            daemon=True,
            name="gesm-usb-monitor",
        )
        self._thread.start()
        logger.info("USBMonitor iniciado. Aguardando inserção de USB...")

    def stop(self):
        self._running = False
        if self._thread and self._thread.is_alive():
            self._thread.join(timeout=3)
        logger.info("USBMonitor parado.")

    def _run(self):
        for device in iter(self._monitor.poll, None):
            if not self._running:
                break

            action = device.action
            dev_node = device.device_node   # ex: /dev/sda1

            if action == "add":
                logger.info(f"USB inserido: {dev_node}")
                self._handle_insert(dev_node)

            elif action == "remove":
                logger.info(f"USB removido: {dev_node}")
                self._current_mount = None
                if self._on_removed:
                    threading.Thread(target=self._on_removed, daemon=True).start()

    def _handle_insert(self, dev_node: str):
        """Aguarda montagem e escaneia o dispositivo."""
        import time

        # Aguarda o OS montar o dispositivo
        mount_point = None
        elapsed = 0.0
        while elapsed < self.MOUNT_WAIT_S:
            mount_point = self._find_mount_point(dev_node)
            if mount_point:
                break
            time.sleep(self.POLL_STEP_S)
            elapsed += self.POLL_STEP_S

        if not mount_point:
            logger.warning(f"USB {dev_node} não foi montado em {self.MOUNT_WAIT_S}s")
            # Tenta encontrar qualquer ponto de montagem recente
            mount_point = self._find_any_new_mount()

        if not mount_point:
            logger.error("Não foi possível determinar o ponto de montagem do USB")
            return

        self._current_mount = mount_point
        logger.info(f"USB montado em: {mount_point}")

        # Escaneia e importa
        found = scan_usb_device(mount_point)
        if not found:
            logger.warning("USB sem arquivos de sequência reconhecidos")
            return

        imported = import_all_from_usb(found)
        logger.info(f"USB: {len(imported)} arquivo(s) importado(s)")

        if imported and self._on_found:
            threading.Thread(
                target=self._on_found,
                args=(imported,),
                daemon=True,
            ).start()

    def _find_mount_point(self, dev_node: str) -> Optional[Path]:
        """Lê /proc/mounts para encontrar onde dev_node está montado."""
        try:
            with open("/proc/mounts") as f:
                for line in f:
                    parts = line.split()
                    if len(parts) >= 2 and parts[0] == dev_node:
                        mp = Path(parts[1])
                        if mp.exists():
                            return mp
        except Exception:
            pass
        return None

    def _find_any_new_mount(self) -> Optional[Path]:
        """Fallback: procura ponto de montagem novo sob /media ou /mnt."""
        for base in [Path("/media"), Path("/mnt")]:
            if not base.exists():
                continue
            for entry in base.rglob("*"):
                if entry.is_dir() and any(entry.iterdir()):
                    return entry
        return None

    # ──────────────────────────────────────────
    # Scan manual (sem esperar evento udev)
    # ──────────────────────────────────────────

    @staticmethod
    def scan_now() -> list[Path]:
        """
        Escaneia imediatamente todos os dispositivos USB já montados.
        Útil ao iniciar o sistema com USB já inserido.
        """
        imported: list[Path] = []

        for base in [Path("/media"), Path("/mnt")]:
            if not base.exists():
                continue
            for mount in base.iterdir():
                if not mount.is_dir():
                    continue
                found = scan_usb_device(mount)
                if found:
                    imported.extend(import_all_from_usb(found))

        if imported:
            logger.success(f"Scan imediato: {len(imported)} arquivo(s) importado(s)")
        else:
            logger.info("Scan imediato: nenhum arquivo de sequência encontrado")

        return imported
