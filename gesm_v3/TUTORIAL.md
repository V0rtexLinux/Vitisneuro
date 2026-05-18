# G.E.S.M. v3.0 — Tutorial Completo de Montagem e Uso
### Vitisneuro Phagochimeris · Powered by Raspberry Pi 5

---

## ÍNDICE

1. [Lista de Materiais](#1-lista-de-materiais)
2. [Diagrama de Ligação Elétrica](#2-diagrama-de-ligação-elétrica)
3. [Montagem do Hardware](#3-montagem-do-hardware)
4. [Instalação do Software](#4-instalação-do-software)
5. [Primeira Inicialização e Calibração](#5-primeira-inicialização-e-calibração)
6. [Como Usar o Sistema](#6-como-usar-o-sistema)
7. [Fluxo Autônomo (Modo Standby)](#7-fluxo-autônomo-modo-standby)
8. [Interpretação do Display OLED](#8-interpretação-do-display-oled)
9. [Manutenção e Solução de Problemas](#9-manutenção-e-solução-de-problemas)
10. [Comandos de Terminal](#10-comandos-de-terminal)

---

## 1. LISTA DE MATERIAIS

### Eletrônica Principal

| Qtd | Componente | Especificação |
|-----|-----------|---------------|
| 1 | Raspberry Pi 5 (ou 4B 8GB) | ARM Cortex-A76, 8GB RAM |
| 1 | Fonte de alimentação RPi | 27W USB-C, **bivolt 100-240V** (funciona em tomada ABNT2 brasileira com adaptador) |
| 1 | Cartão microSD | 64 GB mínimo, Classe A2 (ex: SanDisk Extreme) |
| 1 | Display OLED 2.42" | SSD1309 ou SSD1306, 128×64, interface I2C |
| 1 | Conversor ADC | ADS1115 (16-bit, 4 canais, I2C) |
| 2 | Driver de motor L298N | Dual H-Bridge, 2A por canal |
| 9 | Bomba peristáltica de micro-fluxo | 3-6V DC, 0.1-2 mL/min (para A, T, C, G, TCA, Iodo, CAP, BASE, LIS) |
| 1 | Módulo relé 2 canais | 5V, contato NA/NF, isolamento óptico |
| 1 | Botão tátil START | 12mm, momentâneo, com LED (verde) |
| 1 | Botão tátil ABORT | 12mm, momentâneo, com LED (vermelho) |
| 3 | LED 5mm | Verde (READY), Azul (RUNNING), Vermelho (ERROR) |
| 3 | Resistor 330Ω | Para os LEDs |

### Sensores Analógicos

| Qtd | Componente | Conexão |
|-----|-----------|---------|
| 1 | Eletrodo de pH industrial | BNC → ADS1115 Canal 0 |
| 1 | Eletrodo de O₂ dissolvido (Clark) | BNC → ADS1115 Canal 1 |
| 1 | Termistor NTC 10kΩ (B=3950) | Divisor resistivo → ADS1115 Canal 2 |
| 1 | LDR (Fotoresistor) | Divisor resistivo → ADS1115 Canal 3 |
| 1 | Laser de diodo 650nm | 3-5V DC, controlado por GPIO 40 |

### Biorreator (Tanque Verde)

| Qtd | Componente | Função |
|-----|-----------|--------|
| 1 | Frasco Pyrex/Borossilicato 500mL | Câmara de cultivo |
| 1 | Tampa com 8 furos rosqueados | Entradas de sensores e tubos |
| 2m | Tubo PTFE (Teflon) 1/8" | Condução de reagentes |
| 1 | Serpentina de cobre 6mm | Troca de calor |
| 1 | Kit Water Cooling PC 240mm | Radiador + bomba d'água + mangueiras |
| 1 | Filtro 0.22 µm | Filtração final (seringa Millipore) |

### Alimentação

| Componente | Tensão | Corrente |
|-----------|--------|---------|
| Raspberry Pi 5 | 5V (USB-C) | 5A |
| Bombas peristálticas | 5V | 300mA cada |
| Laser diodo | 3.3V (GPIO) | 30mA |
| Módulo relé | 5V (GPIO) | 70mA |
| OLED + ADS1115 | 3.3V (I2C) | 20mA |

> **TOMADA BRASIL:** A fonte oficial do RPi 5 (27W USB-C) é **bivolt 100-240V~50/60Hz**.  
> Em Águas Claras (Brasília), a rede é **220V**. Use um adaptador ABNT2 padrão (tipo N, 2 pinos redondos + terra).  
> NÃO use transformador — a fonte já aceita 220V nativamente.

---

## 2. DIAGRAMA DE LIGAÇÃO ELÉTRICA

```
RASPBERRY PI 5 — PINOUT BCM
═══════════════════════════════════════════════════════════

POWER
  Pin 1  (3.3V) ──┬── OLED VCC
                  ├── ADS1115 VDD
                  └── LDR (divisor) + Termistor (divisor)
  Pin 2  (5V)   ──┬── L298N #1 VSS
                  └── L298N #2 VSS
  Pin 6  (GND)  ──── GND comum (todos os módulos)

I2C (OLED + ADS1115)
  Pin 3  (SDA/GPIO2) ──┬── OLED SDA
                       └── ADS1115 SDA
  Pin 5  (SCL/GPIO3) ──┬── OLED SCL
                       └── ADS1115 SCL

BOMBAS PERISTÁLTICAS via L298N
  ┌──────────────────────────────────────────────────────┐
  │ Bomba A   │ IN1=GPIO5  IN2=GPIO6  ENA(PWM)=GPIO12   │
  │ Bomba T   │ IN1=GPIO13 IN2=GPIO19 ENA(PWM)=GPIO18   │
  │ Bomba C   │ IN1=GPIO26 IN2=GPIO16 ENA(PWM)=GPIO23   │
  │ Bomba G   │ IN1=GPIO20 IN2=GPIO21 ENA(PWM)=GPIO24   │
  │ Bomba TCA │ IN1=GPIO17 IN2=GPIO27 ENA(PWM)=GPIO25   │
  │ Bomba IOD │ IN1=GPIO22 IN2=GPIO10 ENA(PWM)=GPIO8    │
  │ Bomba CAP │ IN1=GPIO9  IN2=GPIO11 ENA(PWM)=GPIO7    │
  │ Bomba BASE│ IN1=GPIO0  IN2=GPIO1  ENA(PWM)=GPIO4    │
  │ Bomba LIS │ IN1=GPIO14 IN2=GPIO15 ENA(PWM)=GPIO3    │
  └──────────────────────────────────────────────────────┘

RELÉS (Controle Térmico)
  GPIO2  ──── RELÉ 1 IN  →  Bomba d'água (Water Cooling)
  GPIO3  ──── RELÉ 2 IN  →  Resistência de aquecimento (Peltier)

SCANNER OD600
  GPIO40 ──── Laser diodo 650nm (VCC via transistor BC547)
  GPIO37 ──── LDR (interrupção)   [ADS1115 Canal 3 = leitura analógica]

BOTÕES E LEDS
  GPIO34 ──── Botão START  (pull-up interno, ativo LOW)
  GPIO35 ──── Botão ABORT  (pull-up interno, ativo LOW)
  GPIO36 ──── LED verde  READY   (via resistor 330Ω)
  GPIO38 ──── LED azul   RUNNING (via resistor 330Ω)
  GPIO40 ──── LED vermelho ERROR  (via resistor 330Ω)
             ⚠ GPIO40 compartilhado com laser — usar transistor

ADS1115 — CANAIS ANALÓGICOS
  Canal A0 ──── Eletrodo de pH    (0-3.3V → pH 0-14)
  Canal A1 ──── Eletrodo O₂      (0-3.3V → 0-20 mg/L)
  Canal A2 ──── Termistor NTC    (divisor 10kΩ/10kΩ → °C)
  Canal A3 ──── LDR OD600       (divisor 10kΩ/LDR → absorbância)
```

---

## 3. MONTAGEM DO HARDWARE

### Passo 1 — Preparar o Raspberry Pi

1. Grave o **Raspberry Pi OS Lite 64-bit** (Bookworm) no microSD usando o Raspberry Pi Imager
2. Antes de ejetar, configure via Imager:
   - **Hostname:** `gesm`
   - **Usuário:** `pi` / Senha: (escolha uma senha forte)
   - **SSH:** Habilitado
   - **Wi-Fi:** Configure com sua rede (para atualizações)
3. Insira o cartão no RPi

### Passo 2 — Montar o Display OLED

Conecte o OLED 2.42" (SSD1309) ao barramento I2C:

```
OLED        RPi
─────       ─────────────
VCC   →     Pino 1  (3.3V)
GND   →     Pino 6  (GND)
SDA   →     Pino 3  (GPIO2/SDA)
SCL   →     Pino 5  (GPIO3/SCL)
```

Verifique com: `sudo i2cdetect -y 1` (deve aparecer `0x3C`)

### Passo 3 — Montar o ADS1115

```
ADS1115     RPi
──────────  ──────────────
VDD   →     Pino 1  (3.3V)
GND   →     Pino 6  (GND)
SDA   →     Pino 3  (GPIO2)
SCL   →     Pino 5  (GPIO3)
ADDR  →     GND     (endereço 0x48)
```

Verifique com: `sudo i2cdetect -y 1` (deve aparecer `0x3C` e `0x48`)

### Passo 4 — Conectar os Drivers L298N

Para cada bomba peristáltica:
1. Conecte **VCC da bomba** ao pino 5V+ do L298N
2. Conecte **GND da bomba** ao GND do L298N
3. Ligue os pinos IN1, IN2 e ENA conforme a tabela do diagrama
4. Remova o jumper ENA do L298N (o PWM é controlado pelo RPi)

**Atenção:** Os L298N precisam de alimentação 5V externa (bateria Li-Ion ou fonte 5V/3A separada) para as bombas. O RPi não fornece corrente suficiente.

### Passo 5 — Montar o Scanner OD600

```
     [Laser 650nm]
          |
          | (feixe atravessa o vidro Pyrex)
          |
     [Biorreator Pyrex]
          |
          | (feixe atenuado pela cultura)
          |
     [LDR + divisor 10kΩ]
          |
     ADS1115 Canal A3
```

1. Posicione o laser e o LDR em lados opostos do frasco Pyrex
2. Alinhe-os na mesma altura — o feixe deve atravessar o líquido
3. Fixe com suporte impresso em 3D ou abraçadeiras de nylon

### Passo 6 — Sistema de Refrigeração

1. Envolva o frasco Pyrex com a serpentina de cobre
2. Conecte a serpentina ao kit water cooling (entrada/saída)
3. Ligue a bomba d'água e o ventilador do radiador ao **RELÉ 1** (GPIO2)
4. Ligue a resistência de aquecimento ao **RELÉ 2** (GPIO3)

### Passo 7 — Botões e LEDs

```
Botão START (GPIO34):
  GPIO34 ──── [Botão] ──── GND
  (pull-up interno: HIGH em repouso, LOW quando pressionado)

LED READY (GPIO36):
  GPIO36 ──── [330Ω] ──── [LED verde] ──── GND
```

Repita o padrão para ABORT (GPIO35) e os outros LEDs.

---

## 4. INSTALAÇÃO DO SOFTWARE

### Conectar ao Raspberry Pi

```bash
# Pelo terminal do seu computador (Linux/Mac) ou PuTTY (Windows):
ssh pi@gesm.local
# ou pelo IP: ssh pi@192.168.X.X
```

### Copiar o Pacote G.E.S.M.

Transfira o arquivo `gesm_v3.tar.gz` para o RPi:

```bash
# Do seu computador para o RPi:
scp gesm_v3.tar.gz pi@gesm.local:/home/pi/

# No RPi, extrair:
cd /home/pi
tar -xzf gesm_v3.tar.gz
cd gesm_v3
```

### Executar o Instalador

```bash
sudo bash install.sh
```

O instalador executa automaticamente:
- ✓ Habilita I2C, SPI e GPIO no boot
- ✓ Instala dependências do sistema (Python, bibliotecas C)
- ✓ Cria ambiente Python virtual isolado
- ✓ Instala todas as bibliotecas Python (Biopython, TensorFlow, etc.)
- ✓ Registra o serviço systemd para **auto-boot**
- ✓ Configura regras udev para montagem automática de USB
- ✓ Configura pull-up nos pinos dos botões

**Tempo estimado:** 10-20 minutos (download das libs Python)

### Reiniciar

```bash
sudo reboot
```

Após o reboot, o G.E.S.M. inicia automaticamente em **15 segundos**.

---

## 5. PRIMEIRA INICIALIZAÇÃO E CALIBRAÇÃO

Na primeira vez, o sistema treina os modelos de Machine Learning (TensorFlow).  
Isso ocorre automaticamente e demora **5-10 minutos**. O OLED exibirá `BOOT`.

### Calibrar os Sensores (OBRIGATÓRIO na primeira vez)

Conecte um teclado + monitor ao RPi, ou abra um segundo terminal SSH:

```bash
cd /home/pi/gesm
sudo systemctl stop gesm            # Para o serviço
source venv/bin/activate            # Ativa o Python virtual
python main.py --mode calibrate     # Calibra sensores interativamente
```

**Sequência de calibração:**

1. **OD600:** Coloque apenas meio de cultivo puro (sem células) no biorreator. Pressione ENTER.
2. **pH buffer 7.00:** Mergulhe o eletrodo no buffer pH 7.00. Aguarde estabilizar (~30s). Pressione ENTER.
3. **pH buffer 4.00:** Mergulhe no buffer pH 4.00. Aguarde. Pressione ENTER.

Após calibrar, reinicie o serviço:
```bash
sudo systemctl start gesm
```

---

## 6. COMO USAR O SISTEMA

### Modo Autônomo (Recomendado)

Após o boot, o OLED exibirá `USB DETECTADO — Insira o pendrive...`

**Passos:**
1. Insira um pendrive USB com arquivo de sequência (`.fasta`, `.gb`, `.fa`, etc.)
2. O sistema escaneia automaticamente
3. Use o botão **START** (clique curto) para navegar entre os arquivos
4. **Segure START por 1 segundo** para selecionar o arquivo
5. O sistema valida com Biopython — aguarde a tela `VALIDANDO DNA`
6. Se validado: tela `DNA VALIDADO OK` + botão `[ START ]` pulsante
7. **Segure START por 1 segundo** para iniciar o pipeline completo
8. Pronto — acompanhe tudo pelo display OLED

### Modo Manual (via Terminal SSH)

```bash
source /home/pi/gesm/venv/bin/activate
cd /home/pi/gesm

# Apenas análise bioinformática (sem acionar hardware):
python main.py --mode analyze --fasta minha_sequencia.fasta

# Apenas síntese de DNA:
python main.py --mode synthesis --fasta minha_sequencia.fasta

# Pipeline completo:
python main.py --mode full --fasta minha_sequencia.fasta

# Predição de estrutura proteica (AlphaFold):
python main.py --mode alphafold --fasta minha_sequencia.fasta
```

### Formatos de Arquivo Aceitos no USB

| Extensão | Formato | Descrição |
|----------|---------|-----------|
| `.fasta`, `.fa`, `.fna` | FASTA | Formato padrão de sequência |
| `.gb`, `.gbk`, `.gbff` | GenBank | Com anotações de genes |
| `.seq` | FASTA | Alguns exportadores usam esta extensão |
| `.ab1` | ABI | Sequenciamento Sanger (cromatograma) |
| `.fastq`, `.fq` | FASTQ | Sequenciamento de nova geração |
| `.embl` | EMBL | Banco europeu de sequências |

---

## 7. FLUXO AUTÔNOMO (MODO STANDBY)

```
Liga na tomada (220V Águas Claras)
           │
           ▼  ~15 segundos
    ┌─────────────────┐
    │   TELA: BOOT    │  G.E.S.M. v3.0 inicializando
    └────────┬────────┘
             │
             ▼
    ┌─────────────────────────────┐
    │   TELA: USB DETECTADO       │  "Insira o pendrive..."
    │   Spinner animado           │  Monitor udev aguardando
    └────────┬────────────────────┘
             │  ← Inserir pendrive USB
             ▼
    ┌─────────────────────────────┐
    │   TELA: USB_SCAN            │  Escaneando arquivos...
    │   Biopython validando       │  Converte GB/ABI → FASTA
    └────────┬────────────────────┘
             │
             ▼
    ┌─────────────────────────────────────────────┐
    │   TELA: USB_MENU                            │
    │   ▶ sequence_chr1.fasta     ← selecionado   │
    │     plasmid_pUC19.gb                        │
    │     gene_vp1.fa                             │
    │   Hold START = selecionar                   │
    └────────┬────────────────────────────────────┘
             │  ← Clique curto = navega
             │  ← Segura 1s = seleciona
             ▼
    ┌─────────────────────────────┐
    │   TELA: VALIDANDO DNA       │
    │   Barras: GC Tm ORF ML      │
    │   Análise Biopython + ML    │
    └────────┬────────────────────┘
             │
       ┌─────┴──────┐
       ▼             ▼
  FALHOU         VALIDADO OK
  (exibe erro)   ┌──────────────────────────────┐
                 │   TELA: WAIT_START            │
                 │   sequence_chr1               │
                 │   8.500.000 bp  GC=52.3%      │
                 │   Tm=71.4°C                   │
                 │   ╔═══════════╗               │
                 │   ║ [ START ] ║  ← pulsante   │
                 │   ╚═══════════╝               │
                 └──────────┬───────────────────┘
                            │  ← Segura START 1s
                            ▼
                   ┌──────────────────┐
                   │  LED azul acende │
                   │  Pipeline inicia │
                   └──────────────────┘
                            │
              ┌─────────────┼──────────────┐
              ▼             ▼              ▼
          Calibração    Síntese DNA    Cultivo
          automática    (Biopython     Bacteriano
          OD600/pH      + TF + OLED)   + ML + OD600
                                           │
                                           ▼
                                    OD600 ≥ 1.2
                                           │
                                           ▼
                                    Purificação
                                    Resfria 4°C
                                    Lisozima
                                    Filtro 0.22µm
                                           │
                                           ▼
                                   PRONTO — Envasar
```

---

## 8. INTERPRETAÇÃO DO DISPLAY OLED

### Tela: SÍNTESE DNA

```
■ SINTESE DNA
──────────────────────────────
NUC: G         STEP:OXIDAR
12,340/8,500,000 bp   GC:51.2%
[████████░░░░░░░░░░░░░░░░░░░░]
0.14%  T=25.1C
COOL:-- 
```

| Campo | Significado |
|-------|-------------|
| `NUC: G` | Nucleotídeo sendo sintetizado agora |
| `STEP: OXIDAR` | Etapa atual do ciclo (DESBLOQUEAR/ACOPLAR/CAPEAR/OXIDAR) |
| `12,340/8,500,000 bp` | Bases sintetizadas / total |
| `GC: 51.2%` | GC content acumulado até agora |
| Barra de progresso | % do pipeline de síntese |
| `COOL:ON` | Water cooling ativo |

### Tela: CULTIVO

```
■ CULTIVO       ╔════════════╗
──────────────  ║   OD600    ║
pH  7.21        ║  gráfico   ║
O2  8.3mg/L     ║  histórico ║
T°  33.4C       ║  ─── 1.2  ║
OD  0.342       ╚════════════╝
COOL ---- ----  OD600
```

| Campo | Significado |
|-------|-------------|
| `pH 7.21` | pH atual (alvo: 7.20 ± 0.15) |
| `O2 8.3mg/L` | Oxigênio dissolvido |
| `T° 33.4C` | Temperatura do biorreator |
| `OD 0.342` | Densidade ótica (trigger em 1.2) |
| Gráfico | Curva histórica do OD600 (linha tracejada = trigger) |
| `COOL/HEAT/BASE` | Atuadores ativos |

### Indicadores de Erro Comuns

| Mensagem OLED | Causa | Solução |
|---------------|-------|---------|
| `CRITICAL: GC_CONTENT_LOW` | GC < 40% na sequência | Verifique se as Fosforamiditas C/G não estão oxidadas |
| `CRITICAL: HOMOPOLYMER` | Run de > 12 bases iguais | Sintetize em dois segmentos separados |
| `WARN: O2 BAIXO` | O₂ < 4 mg/L | Aumente aeração (agitador magnético) |
| `WARN: pH ALTO` | pH > 7.35 | Adicionar HCl diluído manualmente |
| `PUMP_ERROR` | Falha em bomba | Verifique conexão L298N e fusível da bomba |
| `ML_ANOMALIA` | Sensores fora do padrão | Verificar eletrodos e recalibrar |
| `SENSOR_FAIL` | ADS1115 não responde | Verificar conexão I2C (`i2cdetect -y 1`) |

---

## 9. MANUTENÇÃO E CUIDADOS

### Após Cada Ciclo

1. **Lavar o sistema de extração** com **acetonitrila** (evita cimentação por fibras proteicas do Chr 4)
2. **Limpar o vidro Pyrex** — qualquer mancha no caminho óptico do laser causa falso trigger de OD600
3. **Verificar tubos PTFE** por entupimento (especialmente o da Lisozima)
4. **Verificar eletrodo de pH** — limpar com água deionizada e armazenar em solução KCl 3M

### Semanal

- Recalibrar OD600 (blank com meio fresco)
- Recalibrar pH (buffers 4.00 e 7.00)
- Verificar logs de erros: `sudo journalctl -u gesm --since "7 days ago"`
- Verificar espaço em disco: `df -h` (logs podem crescer)

### Limpeza do Laser (OD600 Scanner)

```bash
# Limpar lente do laser com cotonete umedecido em isopropanol 70%
# Aguardar secar completamente antes de ligar
# Verificar alinhamento: o sinal do LDR deve ser > 2.5V sem amostra
```

---

## 10. COMANDOS DE TERMINAL

### Gerenciar o Serviço

```bash
# Ver status atual
sudo systemctl status gesm

# Ver logs em tempo real
sudo journalctl -u gesm -f

# Ver últimas 100 linhas de log
sudo journalctl -u gesm -n 100

# Reiniciar o sistema G.E.S.M.
sudo systemctl restart gesm

# Parar (não reinicia no próximo boot)
sudo systemctl stop gesm
sudo systemctl disable gesm

# Reativar auto-boot
sudo systemctl enable gesm
sudo systemctl start gesm
```

### Verificar Hardware

```bash
# Verificar dispositivos I2C (deve mostrar 0x3C e 0x48)
sudo i2cdetect -y 1

# Verificar GPIO
gpio readall

# Verificar USB montados
lsblk
ls /media/pi/

# Verificar temperatura do RPi
vcgencmd measure_temp
```

### Comandos do G.E.S.M. Direto

```bash
cd /home/pi/gesm
source venv/bin/activate

# Análise de sequência sem hardware
python main.py --mode analyze --fasta sequences/minha.fasta

# Predição estrutural AlphaFold3
python main.py --mode alphafold --fasta sequences/minha.fasta

# Calibrar sensores manualmente
python main.py --mode calibrate

# Pipeline completo
python main.py --mode full --fasta sequences/minha.fasta

# Modo standby (igual ao auto-boot)
python main.py --mode standby
```

### Localização dos Arquivos

```
/home/pi/gesm/
├── main.py              ← Programa principal
├── *.py                 ← Módulos do sistema
├── venv/                ← Ambiente Python virtual
├── sequences/           ← Arquivos FASTA importados do USB
├── models/              ← Modelos TensorFlow treinados
├── alphafold/           ← Cache e resultados AlphaFold3
└── logs/
    ├── gesm_v3.log      ← Log geral do sistema
    ├── data/            ← CSVs e HDF5 de sensores
    └── plots/           ← Gráficos PNG gerados automaticamente
```

---

## SUPORTE E DIAGNÓSTICO RÁPIDO

**O OLED não acende:**
```bash
sudo i2cdetect -y 1   # Verificar se 0x3C aparece
```

**Botão START não responde:**
```bash
gpio -g read 34   # Deve ler 1 em repouso, 0 ao pressionar
```

**USB não é detectado:**
```bash
sudo dmesg | tail -20   # Ver eventos de hardware recentes
lsblk                   # Listar discos
```

**TensorFlow lento no RPi:**
```bash
# Ativar modo eficiente de energia
sudo cpufreq-set -g performance
```

**Reiniciar tudo do zero:**
```bash
sudo systemctl stop gesm
sudo reboot
```

---

*G.E.S.M. v3.0 — Vitisneuro Phagochimeris*  
*Desenvolvido para Raspberry Pi · Auto-boot via systemd · Auto-mount USB via udev*
