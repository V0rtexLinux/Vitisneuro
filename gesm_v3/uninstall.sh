#!/usr/bin/env bash
# G.E.S.M. v3.0 — Desinstalador
set -euo pipefail
[[ $EUID -eq 0 ]] || { echo "Execute como root: sudo bash uninstall.sh"; exit 1; }

echo "Parando serviço..."
systemctl stop gesm 2>/dev/null || true
systemctl disable gesm 2>/dev/null || true
rm -f /etc/systemd/system/gesm.service
systemctl daemon-reload

echo "Removendo regras udev..."
rm -f /etc/udev/rules.d/99-gesm-usb.rules
udevadm control --reload-rules

echo "Removendo sudoers..."
rm -f /etc/sudoers.d/gesm

echo "Removendo diretório de instalação..."
rm -rf /home/pi/gesm

echo "G.E.S.M. removido com sucesso."
