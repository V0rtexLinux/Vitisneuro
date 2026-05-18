#!/usr/bin/env bash
# ─────────────────────────────────────────────────────────────────────────────
# G.E.S.M. v3.0 — Script de Instalação Automática
# Compatível com: Raspberry Pi OS (Bookworm/Bullseye) 64-bit
# Execução: sudo bash install.sh
# ─────────────────────────────────────────────────────────────────────────────
set -euo pipefail

RED='\033[0;31m'; GREEN='\033[0;32m'; YELLOW='\033[1;33m'
CYAN='\033[0;36m'; BOLD='\033[1m'; NC='\033[0m'

INSTALL_DIR="/home/pi/gesm"
VENV_DIR="$INSTALL_DIR/venv"
SERVICE_NAME="gesm"
LOG_DIR="$INSTALL_DIR/logs"
MODEL_DIR="$INSTALL_DIR/models"
SEQ_DIR="$INSTALL_DIR/sequences"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

banner() {
    echo -e "${CYAN}${BOLD}"
    echo "╔══════════════════════════════════════════════════════╗"
    echo "║         G.E.S.M. v3.0 — Vitisneuro Phagochimeris    ║"
    echo "║              Instalador Automático RPi               ║"
    echo "╚══════════════════════════════════════════════════════╝"
    echo -e "${NC}"
}

step() { echo -e "${CYAN}[•]${NC} $1"; }
ok()   { echo -e "${GREEN}[✓]${NC} $1"; }
warn() { echo -e "${YELLOW}[!]${NC} $1"; }
fail() { echo -e "${RED}[✗]${NC} $1"; exit 1; }

check_root() {
    [[ $EUID -eq 0 ]] || fail "Execute como root: sudo bash install.sh"
}

check_rpi() {
    if ! grep -qi "raspberry" /proc/device-tree/model 2>/dev/null; then
        warn "Não detectado Raspberry Pi. Continuando mesmo assim..."
    else
        MODEL=$(cat /proc/device-tree/model)
        ok "Hardware: $MODEL"
    fi
}

enable_interfaces() {
    step "Habilitando I2C, SPI e GPIO..."
    raspi-config nonint do_i2c 0   2>/dev/null || warn "raspi-config I2C falhou"
    raspi-config nonint do_spi 0   2>/dev/null || warn "raspi-config SPI falhou"

    # Adiciona pi ao grupo gpio e i2c
    usermod -aG gpio,i2c,spi pi 2>/dev/null || true

    # Habilita I2C no boot se não estiver
    if ! grep -q "^dtparam=i2c_arm=on" /boot/firmware/config.txt 2>/dev/null; then
        echo "dtparam=i2c_arm=on"   >> /boot/firmware/config.txt
        echo "dtparam=i2c_arm_baudrate=400000" >> /boot/firmware/config.txt
        ok "I2C habilitado no config.txt"
    fi

    # Habilita GPIO pull-up para os botões
    if ! grep -q "gpio=34,35=ip,pu" /boot/firmware/config.txt 2>/dev/null; then
        echo "gpio=34,35=ip,pu" >> /boot/firmware/config.txt
        ok "Pull-up GPIO 34/35 configurado"
    fi

    ok "Interfaces habilitadas"
}

install_system_deps() {
    step "Instalando dependências do sistema..."
    apt-get update -qq
    apt-get install -y --no-install-recommends \
        python3 python3-venv python3-pip python3-dev \
        python3-smbus i2c-tools \
        libjpeg-dev zlib1g-dev libfreetype6-dev \
        libopenblas-dev libatlas-base-dev libhdf5-dev \
        libgpiod2 gpiod \
        udev \
        fonts-dejavu-core \
        git curl wget \
        libffi-dev libssl-dev \
        2>/dev/null
    ok "Dependências do sistema instaladas"
}

create_directories() {
    step "Criando estrutura de diretórios..."
    for d in "$INSTALL_DIR" "$LOG_DIR" "$LOG_DIR/data" "$LOG_DIR/plots" \
              "$MODEL_DIR" "$SEQ_DIR" \
              "$INSTALL_DIR/alphafold/cache" "$INSTALL_DIR/alphafold/predictions"; do
        mkdir -p "$d"
        chown pi:pi "$d"
    done
    ok "Diretórios criados em $INSTALL_DIR"
}

copy_files() {
    step "Copiando arquivos do G.E.S.M...."
    cp -r "$SCRIPT_DIR/"*.py   "$INSTALL_DIR/" 2>/dev/null || true
    cp -r "$SCRIPT_DIR/"*.fasta "$INSTALL_DIR/" 2>/dev/null || true
    cp -r "$SCRIPT_DIR/"*.txt  "$INSTALL_DIR/" 2>/dev/null || true
    cp -r "$SCRIPT_DIR/"*.md   "$INSTALL_DIR/" 2>/dev/null || true
    chown -R pi:pi "$INSTALL_DIR"
    ok "Arquivos copiados para $INSTALL_DIR"
}

create_venv() {
    step "Criando ambiente Python virtual..."
    sudo -u pi python3 -m venv "$VENV_DIR"
    ok "Virtualenv criado em $VENV_DIR"
}

install_python_deps() {
    step "Instalando dependências Python (pode demorar 5-15 min)..."

    # Atualiza pip e wheel primeiro
    sudo -u pi "$VENV_DIR/bin/pip" install --upgrade pip wheel setuptools -q

    # Instala dependências em blocos para melhor gestão de erros
    DEPS_HARDWARE="RPi.GPIO luma.oled luma.core Pillow adafruit-circuitpython-ads1x15 adafruit-blinka pyudev"
    DEPS_BIO="biopython primer3-py"
    DEPS_ML="tensorflow scikit-learn joblib numpy scipy"
    DEPS_DATA="pandas matplotlib seaborn h5py"
    DEPS_CLI="tqdm rich click loguru pyyaml requests aiohttp psutil"

    for group_name in "Hardware" "Bioinformática" "ML/TF" "Dados/Plots" "CLI/Utils"; do
        case "$group_name" in
            "Hardware")      DEPS="$DEPS_HARDWARE" ;;
            "Bioinformática") DEPS="$DEPS_BIO" ;;
            "ML/TF")         DEPS="$DEPS_ML" ;;
            "Dados/Plots")   DEPS="$DEPS_DATA" ;;
            "CLI/Utils")     DEPS="$DEPS_CLI" ;;
        esac
        step "  Instalando $group_name..."
        sudo -u pi "$VENV_DIR/bin/pip" install $DEPS -q 2>&1 | \
            grep -v "^Downloading\|^Installing\|^Collecting\|^Using" || true
        ok "  $group_name instalado"
    done

    ok "Todas as dependências Python instaladas"
}

install_service() {
    step "Instalando serviço systemd..."
    cp "$SCRIPT_DIR/gesm.service" /etc/systemd/system/gesm.service
    systemctl daemon-reload
    systemctl enable gesm.service
    ok "Serviço gesm instalado e habilitado no boot"
}

configure_udev() {
    step "Configurando regras udev para USB..."
    cat > /etc/udev/rules.d/99-gesm-usb.rules << 'EOF'
# G.E.S.M. v3.0 — Auto-montagem USB para o usuário pi
ACTION=="add", SUBSYSTEM=="block", KERNEL=="sd[a-z][0-9]", \
    ENV{ID_FS_TYPE}!="", \
    RUN+="/bin/systemd-mount --no-block --automount=yes --collect $devnode /media/pi/%k"
ACTION=="remove", SUBSYSTEM=="block", KERNEL=="sd[a-z][0-9]", \
    RUN+="/bin/systemd-umount /media/pi/%k"
EOF
    udevadm control --reload-rules
    ok "Regras udev configuradas"
}

configure_sudoers() {
    step "Configurando permissões sudo para o serviço..."
    cat > /etc/sudoers.d/gesm << 'EOF'
pi ALL=(ALL) NOPASSWD: /bin/systemctl start gesm
pi ALL=(ALL) NOPASSWD: /bin/systemctl stop gesm
pi ALL=(ALL) NOPASSWD: /bin/systemctl restart gesm
EOF
    chmod 0440 /etc/sudoers.d/gesm
    ok "Permissões sudo configuradas"
}

print_summary() {
    echo ""
    echo -e "${GREEN}${BOLD}════════════════════════════════════════════════════════${NC}"
    echo -e "${GREEN}${BOLD}  G.E.S.M. v3.0 instalado com sucesso!${NC}"
    echo -e "${GREEN}${BOLD}════════════════════════════════════════════════════════${NC}"
    echo ""
    echo -e "  ${CYAN}Diretório:${NC}  $INSTALL_DIR"
    echo -e "  ${CYAN}Logs:${NC}       $LOG_DIR/gesm_v3.log"
    echo -e "  ${CYAN}Sequências:${NC} $SEQ_DIR"
    echo -e "  ${CYAN}Modelos ML:${NC} $MODEL_DIR"
    echo ""
    echo -e "  ${YELLOW}O sistema iniciará automaticamente no próximo boot.${NC}"
    echo ""
    echo -e "  Comandos úteis:"
    echo -e "  ${CYAN}sudo systemctl status gesm${NC}    — ver status"
    echo -e "  ${CYAN}sudo journalctl -u gesm -f${NC}    — ver logs ao vivo"
    echo -e "  ${CYAN}sudo systemctl restart gesm${NC}   — reiniciar"
    echo -e "  ${CYAN}sudo systemctl stop gesm${NC}      — parar"
    echo ""
    echo -e "  ${YELLOW}RECOMENDADO: reinicie o RPi agora:${NC}"
    echo -e "  ${CYAN}sudo reboot${NC}"
    echo ""
}

# ── Execução ──────────────────────────────────────────────────────────────────
banner
check_root
check_rpi
enable_interfaces
install_system_deps
create_directories
copy_files
create_venv
install_python_deps
install_service
configure_udev
configure_sudoers
print_summary
