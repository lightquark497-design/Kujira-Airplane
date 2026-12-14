# 重力波・SAW・マルチフェロイック三者結合システム 統合設計書

## 1. 概念と物理的つながり

重力波・SAW（弾性表面波）・マルチフェロイックの組み合わせは、微小な時空間の歪み（重力波）を固体表面の弾性波（SAW）と電気・磁気の結合（マルチフェロイック効果）を利用して高感度に検出・制御する、次世代の固体物理および量子センシングの概念です。

### 各要素の役割

* **重力波（Gravitational Waves）**: 時空間の曲率のさざ波であり、物質を通過する際に極めて微小なひずみ（Strain, $h \sim 10^{-21}$ オーダー）を引き起こします。

* **SAW（Surface Acoustic Wave：弾性表面波）**: 固体表面を伝わる音響波（フォノン）です。光速よりも約5桁遅いため、同じ周波数でも波長が極めて短く、チップ上に高密度な共振器や遅延線を形成できます。重力波による空間の周期的な伸縮は、固体結晶の格子振動（フォノン／SAW）と共鳴的に結合する可能性があります（ウェーバー棒のチップスケール・表面波版）。

* **マルチフェロイック（Multiferroics）**: 強磁性（スピン）と強誘電性（電気分極）、さらに強弾性（ひずみ）が共存し、互いに強く結合（電気磁気効果・磁気弾性効果）している物質です。圧電効果によって励起されたSAWのひずみが、磁気弾性効果を通じてマルチフェロイック材料内のスピン波（マグノン）を効率よく駆動します（マグノン・フォノン結合）。

### 統合システムとしての変換プロセス

| 変換プロセス | 物理メカニズム | 期待される機能・メリット | 
| ----- | ----- | ----- | 
| **重力波** $\rightarrow$ **格子ひずみ** | 時空間の伸縮による結晶格子の励起 | 特定の周波数帯（高周波重力波など）との共鳴 | 
| **格子ひずみ** $\rightarrow$ **SAW増幅** | 圧電・強弾性基板上での表面波伝搬 | チップ上での波の閉じ込めと $Q$ 値（共振鋭敏度）の向上 | 
| **SAW** $\rightarrow$ **電磁気信号** | マルチフェロイックの磁気弾性・電気磁気結合 | 微小な機械的ひずみを、スピン状態や電磁信号へ高効率に変換・読み出し | 

### 主な応用・研究の方向性

1. **超小型・高周波重力波センサー（テーブルトップ検出器）**: 大型干渉計（LIGOやKAGRAなど）が苦手とする $\text{MHz} \sim \text{GHz}$ 帯の高周波重力波（初期宇宙や原始ブラックホール由来など）を、SAWの共振周波数と合わせてチップ上で捉える試み。

2. **量子トランスデューサ（量子状態変換）**: SAW（フォノン）とマルチフェロイック中のマグノン（スピン）を結合させ、マイクロ波量子ビットや光量子状態と相互作用させることで、標準量子限界（SQL）を超える高感度なひずみ計測（量子センシング）を実現。

3. **双方向通信・エネルギー変換の理論モデル**: 外部からの電磁場制御によってマルチフェロイック基板上のSAW（質量・エネルギー密度の周期変動）を極限まで高密度に励起し、微小な重力場摂動や時空間結合の検証実験に用いるアプローチ。

## 2. 物理理論・数式モデル（三者結合ハミルトニアン）

系全体のダイナミクスは、重力波の摂動（ひずみテンソル $h_{\mu\nu}$）、弾性表面波の量子化（フォノン演算子 $b, b^\dagger$）、およびマルチフェロイック内のスピン波の量子化（マグノン演算子 $m, m^\dagger$）を用いた有効ハミルトニアンで記述されます。

$$
H_{\text{total}} = H_0 + H_{\text{GW-ph}} + H_{\text{ph-mag}} + H_{\text{ME}}
$$

1. **自由振動項 (**$H_0$**)**:

   $$
   H_0 = \hbar \omega_b b^\dagger b + \hbar \omega_m m^\dagger m
   $$

   （$\omega_b$: SAW共振周波数、$\omega_m$: 強磁性共鳴・マグノン周波数）

2. **重力波－フォノン結合項 (**$H_{\text{GW-ph}}$**)**:
   横・トレースなしゲージ（TTゲージ）における重力波 $h_{ij}(t)$ が結晶格子に及ぼす潮汐力（リーマン曲率テンソル $R_{0i0j} = -\frac{1}{2}\ddot{h}_{ij}$）による励起です。

   $$
   H_{\text{GW-ph}} = \hbar g_{\text{GW}}(t)(b + b^\dagger), \quad g_{\text{GW}}(t) \propto \sqrt{\frac{M_{\text{eff}} L^2 \omega_b}{\hbar}} \ddot{h}_{ij}(t)
   $$

   （$M_{\text{eff}}$: SAWモードの有効質量、$L$: 共振器実効長）

3. **フォノン－マグノン結合項 (**$H_{\text{ph-mag}}$ **/ 磁気弾性結合)**:
   SAWの局所ひずみ $\varepsilon_{ij}$ が磁気異方性を変調し、フォノンとマグノンがエネルギーを交換します。

   $$
   H_{\text{ph-mag}} = \hbar g_{\text{pm}}(b^\dagger m + b m^\dagger)
   $$

   結合定数 $g_{\text{pm}}$ は磁気弾性結合係数 $B_1, B_2$ と飽和磁化 $M_s$ に比例します。

4. **電気磁気結合項 (**$H_{\text{ME}}$**)**:
   マルチフェロイック特有の電気分極 $P$ と磁化 $M$ の直接結合、あるいは圧電層を介した電場 $E$ による周波数・位相の変調項です。外部電圧印加で $\omega_m$ を動的にチューニングし、$\omega_b = \omega_m$ の強結合領域（ポラリトン形成）へ引き込みます。

## 3. 検出限界 $h_{\min}$ の数値評価

重力波に対する共鳴型の最小検出ひずみパワースペクトル密度 $h_{\min}$ ($\text{Hz}^{-1/2}$) は、熱雑音と標準量子限界（零点振動 $n_{\text{th}} + 1/2$）を考慮すると次式で評価されます。

$$
h_{\min}(\omega) = \sqrt{\frac{16\hbar \left(n_{\text{th}} + \frac{1}{2}\right)}{M_{\text{eff}} L^2 \omega^3 Q}}, \quad n_{\text{th}} = \frac{1}{\exp\left(\frac{\hbar\omega}{k_B T}\right) - 1}
$$

### 算出結果（共振器実効長 $L = 1\text{ cm}$、有効質量 $M_{\text{eff}} = 1\text{ ng}$）

| 周波数 $f$ | 機械的 $Q$ 値 | 動作温度 $T$ | 熱フォノン数 $n_{\text{th}}$ | 最小検出ひずみ $h_{\min}$ ($\text{Hz}^{-1/2}$) | 
| ----- | ----- | ----- | ----- | ----- | 
| $100\text{ MHz}$ | $10^6$ | $10\text{ mK}$ | $1.62$ | $1.20 \times 10^{-26}$ | 
| $1.0\text{ GHz}$ | $10^5$ | $10\text{ mK}$ | $8.30 \times 10^{-3}$ | $5.88 \times 10^{-28}$ | 
| $1.0\text{ GHz}$ | $10^6$ | $10\text{ mK}$ | $8.30 \times 10^{-3}$ | $1.86 \times 10^{-28}$ | 
| $1.0\text{ GHz}$ | $10^6$ | $4.0\text{ K}$ | $82.8$ | $2.38 \times 10^{-27}$ | 
| $5.0\text{ GHz}$ | $10^6$ | $10\text{ mK}$ | $3.79 \times 10^{-11}$ | $1.65 \times 10^{-29}$ | 
| $5.0\text{ GHz}$ | $10^7$ | $10\text{ mK}$ | $3.79 \times 10^{-11}$ | $5.22 \times 10^{-30}$ | 

* **設計指針**: $1\text{ GHz}$ 以上かつ $10\text{ mK}$ 環境では熱励起フォノン $n_{\text{th}} \ll 1$ となり、ノイズフロアが量子零点振動（$1/2$）で律速されます。また、$g_{\text{pm}} / 2\pi \sim 10\text{–}50\text{ MHz}$、$\kappa_b \sim 1\text{ kHz}$、$\kappa_m \sim 1\text{ MHz}$ において協同性 $C = \frac{4 g_{\text{pm}}^2}{\kappa_b \kappa_m} > 10^3$ となり、高効率な量子状態転写が可能です。

## 4. デバイス構造・積層プロセス・チップレイアウト設計

### ヘテロ積層スタック（下層から上層へ）

1. **基板（ベース）**: 128° Y-cut X伝搬 $\text{LiNbO}_3$ 単結晶基板（音速 $v_{\text{SAW}} \approx 3488\text{ m/s}$、電気機械結合係数 $K^2 \approx 5.5\%$）

2. **アコースティック・バッファ層**: $\text{SiO}_2$ または $\text{Al}_2\text{O}_3$（膜厚 $20\text{–}50\text{ nm}$）。格子不整合を緩和し、SAWの弾性エネルギーをロスなく上層へ伝搬させます。

3. **低損失マグノン層**: 単結晶 YIG ($\text{Y}_3\text{Fe}_5\text{O}_{12}$) 薄膜（膜厚 $100\text{–}200\text{ nm}$）。ギルバート減衰定数 $\alpha \sim 10^{-5}$ により長寿命マグノンを実現。

4. **マルチフェロイック制御層**: $\text{BiFeO}_3$ (BFO) 薄膜（膜厚 $50\text{–}100\text{ nm}$、擬立方晶 $(001)_{\text{pc}}$ 配向）。ゲート電圧印加により強誘電分極を反転・変調させ、交換バイアス結合を通じて隣接するYIGのマグノン周波数 $\omega_m$ を静電的に微調整します。

5. **超伝導電極・反射器**: Nb（ニオブ）または Al（アルミニウム）（膜厚 $80\text{–}100\text{ nm}$）。極低温下で $Q > 10^5 \sim 10^6$ を達成。

### IDT（すだれ状電極）およびブラッグ反射器パラメータ

| ターゲット周波数 $f$ | SAW波長 $\lambda$ | IDT電極指幅（$\lambda / 4$） | 推奨リソグラフィ手法 | 
| ----- | ----- | ----- | ----- | 
| $100\text{ MHz}$ | $34.88\ \mu\text{m}$ | $8.72\ \mu\text{m}$ | i線ステッパー / コンタクト露光 | 
| $1.0\text{ GHz}$ | $3.488\ \mu\text{m}$ | $872.0\text{ nm}$ | KrFエキシマ / 電子線描画 (EB) | 
| $5.0\text{ GHz}$ | $0.698\ \mu\text{m}$ | $174.4\text{ nm}$ | 電子線描画 (EB) / EUV | 

* **共振器構成**: IDTの対数を $N_{\text{IDT}} = 20\text{–}30$ 対に抑え、両外側に $N_{\text{ref}} = 400\text{–}600$ 本のショート型ブラッグ反射器を配置して実効長 $L \approx 1\text{ cm}$ のファブリー・ペロー共振器を形成します。

### チップレイアウト・アイソレーション指針

* **チップ内ゾーニング**:

  * **Zone A（SAW・YIG/BFO相互作用領域）**: チップ左端に配置し、裏面の超伝導マイクロコイルで面内方向に局所バイアス磁場 $B_0$（$100\text{–}180\text{ mT}$）を印加。

  * **Zone B（3D空洞共振器結合アンテナ・CPW）**: Zone AからZone Cへマグノン信号を導く伝送路（空間距離 $\ge 5\text{ mm}$ 確保）。

  * **Zone C（超伝導トランズモン量子ビット＆DC-SQUID領域）**: チップ右端に配置し、パーマロイ＋アルミニウムの二重磁気シールドキャップで覆い、漏れ磁場を $1\ \mu\text{T}$ 以下に遮断。

* **BFOゲート配線のRFアイソレーション**: ゲート電極直前にオンチップ・バンドストップフィルタ（$\lambda/4$ オープンスタブ＋スパイラルインダクタ）を挿入し、GHz帯エネルギーの漏洩を防止。

* **磁束トラップ対策**: グラウンドプレーン全面に直径 $2\text{–}5\ \mu\text{m}$ のモート（磁束トラップ用ホールアレイ）を $20\ \mu\text{m}$ ピッチで配置。

## 5. 量子回路・単一マグノンQND読み出し系

```
[SAW共振器 (フォノン b)] 
       │  (磁気弾性結合 g_pm)
[YIG/BFO薄膜 (マグノン m)] 
       │  (磁気双極子結合 g_mc)
[3D超伝導マイクロ波空洞共振器 (光子 a)] 
       │  (電気双極子結合 g_qc)
[超伝導トランズモン量子ビット (q) + DC-SQUID読み出し]

```

* **分散領域（Dispersive Regime）でのQND測定**: 周波数離調 $\Delta = \vert\omega_q - \omega_m\vert \gg g_{\text{qm}}$ に設定することで有効ハミルトニアンが分散シフト項 $\hbar \chi_{\text{qm}} \sigma_z m^\dagger m$ を持ち、マグノン数に応じて量子ビットの共鳴周波数が $\pm \chi_{\text{qm}}$ シフトします。

* **ラムゼー干渉シーケンス**: $\pi/2$ パルス照射 $\rightarrow$ 相互作用待機時間 $\tau \approx \pi / (2\chi_{\text{qm}})$ $\rightarrow$ 第2 $\pi/2$ パルス照射により、マグノン1個存在時に量子ビットが $\vert e\rangle$ へ反転。これをJPAおよびDC-SQUIDで単一ショット読み出しします。

## 6. Pythonシミュレーションコード（ラビ振動・QND読み出しフィデリティ）

```
import numpy as np
from scipy.linalg import expm

# 1. 基本演算子の定義 (ヒルベルト空間: フォノン N_b=3, マグノン N_m=3, 量子ビット N_q=2)
N_b, N_m, N_q = 3, 3, 2

def destroy(n):
    return np.diag(np.sqrt(np.arange(1, n)), 1)

b = np.kron(np.kron(destroy(N_b), np.eye(N_m)), np.eye(N_q))
m = np.kron(np.kron(np.eye(N_b), destroy(N_m)), np.eye(N_q))
sz = np.kron(np.kron(np.eye(N_b), np.eye(N_m)), np.array([[1, 0], [0, -1]]))
sx = np.kron(np.kron(np.eye(N_b), np.eye(N_m)), np.array([[0, 1], [1, 0]]))

# 2. 物理パラメータ設定 (単位: rad/us -> 2*pi*MHz)
g_pm = 2 * np.pi * 15.0    # フォノン-マグノン結合定数: 15 MHz
chi_qm = 2 * np.pi * 2.5   # マグノン-量子ビット分散シフト: 2.5 MHz
gamma_b = 2 * np.pi * 0.001 # フォノン減衰率 (Q=10^6 @ 1GHz): 1 kHz
gamma_m = 2 * np.pi * 0.5   # マグノン減衰率 (YIG): 0.5 MHz
gamma_q = 2 * np.pi * 0.02  # 量子ビット位相緩和率 (T2 ~ 8 us)

# 有効ハミルトニアン (回転座標系: omega_b = omega_m)
H_int = g_pm * (b.T @ m + b @ m.T) + chi_qm * (sz @ (m.T @ m))

# 3. ステップA: フォノン -> マグノン状態転写 (真空ラビ振動)
psi_0 = np.zeros((N_b * N_m * N_q, 1), dtype=complex)
idx_10g = 1 * (N_m * N_q) + 0 * N_q + 0
psi_0[idx_10g] = 1.0

t_swap = np.pi / (2 * g_pm)
t_list_swap = np.linspace(0, t_swap * 2, 200)
P_magnon = []

for t in t_list_swap:
    H_eff = H_int - 0.5j * (gamma_b * (b.T @ b) + gamma_m * (m.T @ m))
    psi_t = expm(-1j * H_eff * t) @ psi_0
    prob_m1 = np.real((psi_t.conj().T @ (m.T @ m) @ psi_t)[0, 0])
    P_magnon.append(prob_m1)

max_transfer_eff = max(P_magnon)
print(f"最大フォノン->マグノン転写効率: {max_transfer_eff * 100:.2f}% (所要時間: {t_swap*1000:.2f} ns)")

# 4. ステップB: ラムゼー干渉によるQND読み出しフィデリティ計算
H_qnd = chi_qm * (sz @ (m.T @ m)) - 0.5j * (gamma_m * (m.T @ m) + gamma_q * ((np.eye(N_b * N_m * N_q) - sz) / 2))
U_pi2 = expm(-1j * (np.pi / 4) * sx)

psi_m1 = np.zeros((N_b * N_m * N_q, 1), dtype=complex)
psi_m1[0 * (N_m * N_q) + 1 * N_q + 0] = 1.0

tau_qnd = np.pi / (2 * chi_qm)
psi_after_ramsey = U_pi2 @ expm(-1j * H_qnd * tau_qnd) @ U_pi2 @ psi_m1

P_qubit_e = np.kron(np.kron(np.eye(N_b), np.eye(N_m)), np.array([[0, 0], [0, 1]]))
fidelity_qnd = np.real((psi_after_ramsey.conj().T @ P_qubit_e @ psi_after_ramsey)[0, 0])
print(f"単一マグノン QND読み出しフィデリティ: {fidelity_qnd * 100:.2f}% (待機時間: {tau_qnd*1000:.1f} ns)")

```

## 7. FPGA制御・信号処理アーキテクチャ（トリガ駆動型 QND読み出し系）

### 7.1 単一チャネルQND読み出し制御 (`qnd_magnon_readout_ctrl.v`)

```
`timescale 1ns / 1ps

module qnd_magnon_readout_ctrl #(
    parameter integer DATA_WIDTH = 16,
    parameter integer ACC_WIDTH  = 32,
    parameter integer RAMSEY_WAIT_CYCLES = 100, // 100ns @ 1GHz
    parameter integer READOUT_INT_CYCLES = 200  // 200ns 積分窓
)(
    input  wire                         clk,          // 1GHz システムクロック (ADC同期)
    input  wire                         rst_n,
    input  wire                         gw_trig_in,   // SAWイベント/同期トリガ
    input  wire signed [DATA_WIDTH-1:0] adc_data_in,  // 高速ADC入力 (SQUID IF信号)
    input  wire signed [DATA_WIDTH-1:0] lo_cos_in,    // 基準LO信号 (cos)
    input  wire signed [DATA_WIDTH-1:0] lo_sin_in,    // 基準LO信号 (sin)
    input  wire signed [ACC_WIDTH-1:0]  iq_threshold, // 状態判別閾値
    output reg                          qubit_pi2_trig,
    output reg                          bfo_detune_en,
    output reg                          magnon_detected,
    output reg                          readout_valid
);

    localparam [2:0] ST_IDLE        = 3'd0,
                     ST_SWAP_WAIT   = 3'd1,
                     ST_PI2_FIRST   = 3'd2,
                     ST_RAMSEY_WAIT = 3'd3,
                     ST_PI2_SECOND  = 3'd4,
                     ST_INTEGRATE   = 3'd5,
                     ST_DECIDE      = 3'd6;

    reg [2:0]  state;
    reg [15:0] timer_cnt;

    reg signed [DATA_WIDTH*2-1:0] mult_i;
    reg signed [DATA_WIDTH*2-1:0] mult_q;
    reg signed [ACC_WIDTH-1:0]    acc_i;
    reg signed [ACC_WIDTH-1:0]    acc_q;

    always @(posedge clk or negedge rst_n) begin
        if (!rst_n) begin
            mult_i <= 0;
            mult_q <= 0;
        end else begin
            mult_i <= adc_data_in * lo_cos_in;
            mult_q <= adc_data_in * lo_sin_in;
        end
    end

    always @(posedge clk or negedge rst_n) begin
        if (!rst_n) begin
            state           <= ST_IDLE;
            timer_cnt       <= 16'd0;
            qubit_pi2_trig  <= 1'b0;
            bfo_detune_en   <= 1'b0;
            acc_i           <= 0;
            acc_q           <= 0;
            magnon_detected <= 1'b0;
            readout_valid   <= 1'b0;
        end else begin
            qubit_pi2_trig <= 1'b0;
            readout_valid  <= 1'b0;

            case (state)
                ST_IDLE: begin
                    bfo_detune_en <= 1'b0;
                    acc_i         <= 0;
                    acc_q         <= 0;
                    if (gw_trig_in) begin
                        timer_cnt <= 16'd0;
                        state     <= ST_SWAP_WAIT;
                    end
                end

                ST_SWAP_WAIT: begin
                    if (timer_cnt >= 16'd16) begin
                        bfo_detune_en <= 1'b1;
                        state         <= ST_PI2_FIRST;
                    end else begin
                        timer_cnt <= timer_cnt + 1'b1;
                    end
                end

                ST_PI2_FIRST: begin
                    qubit_pi2_trig <= 1'b1;
                    timer_cnt      <= 16'd0;
                    state          <= ST_RAMSEY_WAIT;
                end

                ST_RAMSEY_WAIT: begin
                    if (timer_cnt >= RAMSEY_WAIT_CYCLES - 1) begin
                        state <= ST_PI2_SECOND;
                    end else begin
                        timer_cnt <= timer_cnt + 1'b1;
                    end
                end

                ST_PI2_SECOND: begin
                    qubit_pi2_trig <= 1'b1;
                    timer_cnt      <= 16'd0;
                    acc_i          <= 0;
                    acc_q          <= 0;
                    state          <= ST_INTEGRATE;
                end

                ST_INTEGRATE: begin
                    acc_i <= acc_i + {{(ACC_WIDTH-16){mult_i[31]}}, mult_i[31:16]};
                    acc_q <= acc_q + {{(ACC_WIDTH-16){mult_q[31]}}, mult_q[31:16]};
                    if (timer_cnt >= READOUT_INT_CYCLES - 1) begin
                        state <= ST_DECIDE;
                    end else begin
                        timer_cnt <= timer_cnt + 1'b1;
                    end
                end

                ST_DECIDE: begin
                    magnon_detected <= (acc_i > iq_threshold) ? 1'b1 : 1'b0;
                    readout_valid   <= 1'b1;
                    state           <= ST_IDLE;
                end

                default: state <= ST_IDLE;
            endcase
        end
    end
endmodule

```

### 7.2 DRAGパルス整形モジュール (`drag_pulse_generator.v`)

```
`timescale 1ns / 1ps

module drag_pulse_generator #(
    parameter integer DATA_WIDTH = 16
)(
    input  wire                         clk,       // 1GHz システムクロック
    input  wire                         rst_n,
    input  wire                         trig_in,   // pi/2 パルス発射トリガ
    input  wire signed [7:0]            drag_beta, // 微分スケーリング係数 (Q7形式)
    output reg  signed [DATA_WIDTH-1:0] dac_i_out, // Iチャネル (ガウシアン)
    output reg  signed [DATA_WIDTH-1:0] dac_q_out, // Qチャネル (DRAG微分補正)
    output reg                          busy
);

    reg [3:0] sample_idx;
    reg signed [DATA_WIDTH-1:0] gauss_rom [0:15];
    reg signed [DATA_WIDTH-1:0] deriv_rom [0:15];

    initial begin
        gauss_rom[0]  = 16'sd432;   gauss_rom[1]  = 16'sd1438;
        gauss_rom[2]  = 16'sd3991;  gauss_rom[3]  = 16'sd9255;
        gauss_rom[4]  = 16'sd17924; gauss_rom[5]  = 16'sd28988;
        gauss_rom[6]  = 16'sd39156; gauss_rom[7]  = 16'sd44167;
        gauss_rom[8]  = 16'sd44167; gauss_rom[9]  = 16'sd39156;
        gauss_rom[10] = 16'sd28988; gauss_rom[11] = 16'sd17924;
        gauss_rom[12] = 16'sd9255;  gauss_rom[13] = 16'sd3991;
        gauss_rom[14] = 16'sd1438;  gauss_rom[15] = 16'sd432;

        deriv_rom[0]  = 16'sd1006;  deriv_rom[1]  = 16'sd2553;
        deriv_rom[2]  = 16'sd5264;  deriv_rom[3]  = 16'sd8669;
        deriv_rom[4]  = 16'sd11064; deriv_rom[5]  = 16'sd10168;
        deriv_rom[6]  = 16'sd5001;  deriv_rom[7]  = 16'sd0;
        deriv_rom[8]  = -16'sd5001; deriv_rom[9]  = -16'sd10168;
        deriv_rom[10] = -16'sd11064;deriv_rom[11] = -16'sd8669;
        deriv_rom[12] = -16'sd5264; deriv_rom[13] = -16'sd2553;
        deriv_rom[14] = -16'sd1006; deriv_rom[15] = 16'sd0;
    end

    wire signed [23:0] scaled_q = deriv_rom[sample_idx] * drag_beta;

    always @(posedge clk or negedge rst_n) begin
        if (!rst_n) begin
            sample_idx <= 4'd0;
            dac_i_out  <= 16'sd0;
            dac_q_out  <= 16'sd0;
            busy       <= 1'b0;
        end else begin
            if (trig_in && !busy) begin
                busy       <= 1'b1;
                sample_idx <= 4'd0;
                dac_i_out  <= gauss_rom[0];
                dac_q_out  <= 16'sd0;
            end else if (busy) begin
                dac_i_out <= gauss_rom[sample_idx];
                dac_q_out <= scaled_q[22:7];
                if (sample_idx == 4'd15) begin
                    busy       <= 1'b0;
                    sample_idx <= 4'd0;
                end else begin
                    sample_idx <= sample_idx + 1'b1;
                end
            end else begin
                dac_i_out <= 16'sd0;
                dac_q_out <= 16'sd0;
            end
        end
    end
endmodule

```

### 7.3 複数共振器アレイ並列処理・同時計数トップモジュール (`saw_array_coincidence_top.v`)

```
`timescale 1ns / 1ps

module saw_array_coincidence_top #(
    parameter integer NUM_NODES         = 4,
    parameter integer DATA_WIDTH        = 16,
    parameter integer ACC_WIDTH         = 32,
    parameter integer COINCIDENCE_MIN   = 3
)(
    input  wire                                       clk,
    input  wire                                       rst_n,
    input  wire                                       gw_trig_in,
    input  wire signed [NUM_NODES*DATA_WIDTH-1:0]     adc_array_in,
    input  wire signed [DATA_WIDTH-1:0]               lo_cos_in,
    input  wire signed [DATA_WIDTH-1:0]               lo_sin_in,
    input  wire signed [ACC_WIDTH-1:0]                node_iq_threshold,
    input  wire signed [ACC_WIDTH+3:0]                coherent_sum_threshold,
    output wire signed [DATA_WIDTH-1:0]               drag_dac_i,
    output wire signed [DATA_WIDTH-1:0]               drag_dac_q,
    output wire                                       bfo_detune_en,
    output reg                                        gw_event_confirmed,
    output reg  [NUM_NODES-1:0]                       node_hit_mask,
    output reg                                        eval_valid
);

    wire [NUM_NODES-1:0] node_detected;
    wire [NUM_NODES-1:0] node_valid;
    wire                 pi2_trig_shared;
    wire [NUM_NODES-1:0] bfo_detune_bus;

    assign bfo_detune_en = bfo_detune_bus[0];

    drag_pulse_generator #(
        .DATA_WIDTH(DATA_WIDTH)
    ) u_drag_gen (
        .clk       (clk),
        .rst_n     (rst_n),
        .trig_in   (pi2_trig_shared),
        .drag_beta (8'sd32),
        .dac_i_out (drag_dac_i),
        .dac_q_out (drag_dac_q),
        .busy      ()
    );

    genvar i;
    generate
        for (i = 0; i < NUM_NODES; i = i + 1) begin : gen_qnd_nodes
            wire signed [DATA_WIDTH-1:0] adc_ch = adc_array_in[(i+1)*DATA_WIDTH-1 : i*DATA_WIDTH];
            wire pi2_trig_local;

            if (i == 0) assign pi2_trig_shared = pi2_trig_local;

            qnd_magnon_readout_ctrl #(
                .DATA_WIDTH         (DATA_WIDTH),
                .ACC_WIDTH          (ACC_WIDTH),
                .RAMSEY_WAIT_CYCLES (100),
                .READOUT_INT_CYCLES (200)
            ) u_node_ctrl (
                .clk             (clk),
                .rst_n           (rst_n),
                .gw_trig_in      (gw_trig_in),
                .adc_data_in     (adc_ch),
                .lo_cos_in       (lo_cos_in),
                .lo_sin_in       (lo_sin_in),
                .iq_threshold    (node_iq_threshold),
                .qubit_pi2_trig  (pi2_trig_local),
                .bfo_detune_en   (bfo_detune_bus[i]),
                .magnon_detected (node_detected[i]),
                .readout_valid   (node_valid[i])
            );
        end
    endgenerate

    integer k;
    reg [7:0] hit_count;

    always @(posedge clk or negedge rst_n) begin
        if (!rst_n) begin
            gw_event_confirmed <= 1'b0;
            node_hit_mask      <= {NUM_NODES{1'b0}};
            eval_valid         <= 1'b0;
        end else begin
            eval_valid <= 1'b0;
            if (&node_valid) begin
                hit_count = 8'd0;
                for (k = 0; k < NUM_NODES; k = k + 1) begin
                    if (node_detected[k]) hit_count = hit_count + 1'b1;
                end
                node_hit_mask      <= node_detected;
                gw_event_confirmed <= (hit_count >= COINCIDENCE_MIN) ? 1'b1 : 1'b0;
                eval_valid         <= 1'b1;
            end
        end
    end
endmodule

```

### 7.4 波形検証・誤検出率評価テストベンチ (`tb_saw_gw_qnd.v`)

```
`timescale 1ns / 1ps

module tb_saw_gw_qnd;

    parameter integer NUM_NODES  = 4;
    parameter integer DATA_WIDTH = 16;
    parameter integer ACC_WIDTH  = 32;

    reg                                   clk;
    reg                                   rst_n;
    reg                                   gw_trig_in;
    reg  signed [NUM_NODES*DATA_WIDTH-1:0] adc_array_in;
    reg  signed [DATA_WIDTH-1:0]          lo_cos_in;
    reg  signed [DATA_WIDTH-1:0]          lo_sin_in;
    reg  signed [ACC_WIDTH-1:0]           node_iq_threshold;

    wire signed [DATA_WIDTH-1:0]          drag_dac_i;
    wire signed [DATA_WIDTH-1:0]          drag_dac_q;
    wire                                  bfo_detune_en;
    wire                                  gw_event_confirmed;
    wire [NUM_NODES-1:0]                  node_hit_mask;
    wire                                  eval_valid;

    integer cycle_cnt;
    integer seed = 32'h12345678;
    reg [NUM_NODES-1:0] sim_magnon_state;

    saw_array_coincidence_top #(
        .NUM_NODES       (NUM_NODES),
        .DATA_WIDTH      (DATA_WIDTH),
        .ACC_WIDTH       (ACC_WIDTH),
        .COINCIDENCE_MIN (3)
    ) dut (
        .clk                    (clk),
        .rst_n                  (rst_n),
        .gw_trig_in             (gw_trig_in),
        .adc_array_in           (adc_array_in),
        .lo_cos_in              (lo_cos_in),
        .lo_sin_in              (lo_sin_in),
        .node_iq_threshold      (node_iq_threshold),
        .coherent_sum_threshold (36'sd0),
        .drag_dac_i             (drag_dac_i),
        .drag_dac_q             (drag_dac_q),
        .bfo_detune_en          (bfo_detune_en),
        .gw_event_confirmed     (gw_event_confirmed),
        .node_hit_mask          (node_hit_mask),
        .eval_valid             (eval_valid)
    );

    initial clk = 0;
    always #0.5 clk = ~clk;

    always @(posedge clk or negedge rst_n) begin
        if (!rst_n) begin
            cycle_cnt    <= 0;
            lo_cos_in    <= 0;
            lo_sin_in    <= 0;
            adc_array_in <= 0;
        end else begin
            cycle_cnt <= cycle_cnt + 1;
            case (cycle_cnt % 4)
                0: begin lo_cos_in <=  16'sd16384; lo_sin_in <=  16'sd0;     end
                1: begin lo_cos_in <=  16'sd0;     lo_sin_in <=  16'sd16384; end
                2: begin lo_cos_in <= -16'sd16384; lo_sin_in <=  16'sd0;     end
                3: begin lo_cos_in <=  16'sd0;     lo_sin_in <= -16'sd16384; end
            endcase

            begin : gen_adc
                integer ch;
                reg signed [15:0] signal_val;
                reg signed [15:0] noise_val;
                for (ch = 0; ch < NUM_NODES; ch = ch + 1) begin
                    noise_val = $dist_normal(seed, 0, 1200);
                    if (sim_magnon_state[ch])
                        signal_val = (lo_cos_in >>> 2) + noise_val;
                    else
                        signal_val = -(lo_cos_in >>> 2) + noise_val;
                    adc_array_in[(ch+1)*16-1 -: 16] <= signal_val;
                end
            end
        end
    end

    task run_trial(input [NUM_NODES-1:0] state_vec, input [8*32-1:0] label);
        begin
            sim_magnon_state = state_vec;
            @(posedge clk);
            gw_trig_in <= 1'b1;
            @(posedge clk);
            gw_trig_in <= 1'b0;
            
            wait(eval_valid == 1'b1);
            @(posedge clk);
            $display("[%0t ns] %0s | Input Mask: %b -> Detected Mask: %b | GW Confirmed: %b",
                     $time, label, state_vec, node_hit_mask, gw_event_confirmed);
            #20;
        end
    endtask

    initial begin
        $dumpfile("saw_gw_qnd_wave.vcd");
        $dumpvars(0, tb_saw_gw_qnd);

        rst_n             = 0;
        gw_trig_in        = 0;
        sim_magnon_state  = 4'b0000;
        node_iq_threshold = 32'sd0;
        #10;
        rst_n = 1;
        #10;

        $display("=== START SAW-MULTIFERROIC GW QND VERIFICATION ===");
        run_trial(4'b0000, "Case 1: Vacuum + Thermal Noise");
        run_trial(4'b0100, "Case 2: Single Node Thermal Glitch");
        run_trial(4'b1110, "Case 3: GW Event (3/4 Nodes Hit)");
        run_trial(4'b1111, "Case 4: GW Event (4/4 Nodes Hit)");
        $display("=== VERIFICATION COMPLETE ===");
        $finish;
    end
endmodule

```

## 8. 24時間常時観測：連続ストリーミング・スライディング窓検出器 & SoC統合

外部トリガなしで未知の重力波バーストを常時捕捉するため、パイプライン化されたスライディング窓移動積分器（CIC / 差分遅延線方式）とパイプラインDSP乗算器を組み合わせ、毎クロック（スループット = 1サンプル/サイクル）で全チャネルのI/Q電力を監視するアーキテクチャです。

### 8.1 連続ストリーミング・スライディング窓検出器 (`continuous_sliding_gw_detector.v`)

```
`timescale 1ns / 1ps

module continuous_sliding_gw_detector #(
    parameter integer NUM_NODES       = 4,
    parameter integer DATA_WIDTH      = 16,
    parameter integer ACC_WIDTH       = 32,
    parameter integer WINDOW_LEN      = 64, // スライディング積分窓長 (64サンプル)
    parameter integer COINCIDENCE_MIN = 3   // 同時バースト認定ノード数
)(
    input  wire                                       clk,
    input  wire                                       rst_n,
    input  wire                                       stream_en,
    
    // 常時ストリーミングADC入力 & NCO基準信号
    input  wire signed [NUM_NODES*DATA_WIDTH-1:0]     adc_array_in,
    input  wire signed [DATA_WIDTH-1:0]               lo_cos_in,
    input  wire signed [DATA_WIDTH-1:0]               lo_sin_in,
    
    // しきい値・不応期パラメータ
    input  wire        [ACC_WIDTH-1:0]                power_threshold,
    input  wire        [15:0]                         deadtime_cycles,
    
    // 64-bit フリーランニング・タイムスタンプカウンタ
    output reg         [63:0]                         timestamp_cnt,
    
    // バースト捕捉イベント＆波形スナップショット出力
    output reg                                        burst_trigger_out,
    output reg         [63:0]                         event_timestamp,
    output reg         [NUM_NODES-1:0]                event_node_mask,
    output reg  signed [NUM_NODES*DATA_WIDTH-1:0]     event_adc_snapshot
);

    // 64-bit グローバルタイムスタンプの常時カウント
    always @(posedge clk or negedge rst_n) begin
        if (!rst_n)
            timestamp_cnt <= 64'd0;
        else if (stream_en)
            timestamp_cnt <= timestamp_cnt + 1'b1;
    end

    wire [NUM_NODES-1:0] node_burst_hit;

    // 各チャネル並列：3段パイプラインDSP乗算 + スライディング窓移動積分器
    genvar ch;
    generate
        for (ch = 0; ch < NUM_NODES; ch = ch + 1) begin : gen_sliding_ch
            wire signed [DATA_WIDTH-1:0] adc_ch = adc_array_in[(ch+1)*DATA_WIDTH-1 : ch*DATA_WIDTH];

            // DSP48E2推論用 3段パイプラインレジスタ (A, B, M, P)
            (* use_dsp = "yes" *) reg signed [DATA_WIDTH-1:0]   a_reg;
            (* use_dsp = "yes" *) reg signed [DATA_WIDTH-1:0]   b_cos_reg, b_sin_reg;
            (* use_dsp = "yes" *) reg signed [DATA_WIDTH*2-1:0] mult_i_reg, mult_q_reg;
            reg signed [15:0] i_trunc, q_trunc;

            always @(posedge clk or negedge rst_n) begin
                if (!rst_n) begin
                    a_reg      <= 0;
                    b_cos_reg  <= 0;
                    b_sin_reg  <= 0;
                    mult_i_reg <= 0;
                    mult_q_reg <= 0;
                    i_trunc    <= 0;
                    q_trunc    <= 0;
                end else begin
                    // Stage 1: 入力レジスタ
                    a_reg     <= adc_ch;
                    b_cos_reg <= lo_cos_in;
                    b_sin_reg <= lo_sin_in;
                    // Stage 2: 乗算レジスタ
                    mult_i_reg <= a_reg * b_cos_reg;
                    mult_q_reg <= a_reg * b_sin_reg;
                    // Stage 3: 上位16bit抽出レジスタ
                    i_trunc <= mult_i_reg[31:16];
                    q_trunc <= mult_q_reg[31:16];
                end
            end

            // スライディング窓用の遅延シフトレジスタ (SRL推論)
            reg signed [15:0] delay_line_i [0:WINDOW_LEN-1];
            reg signed [15:0] delay_line_q [0:WINDOW_LEN-1];
            integer d;
            always @(posedge clk) begin
                delay_line_i[0] <= i_trunc;
                delay_line_q[0] <= q_trunc;
                for (d = 1; d < WINDOW_LEN; d = d + 1) begin
                    delay_line_i[d] <= delay_line_i[d-1];
                    delay_line_q[d] <= delay_line_q[d-1];
                end
            end

            // 移動積分器: Acc[n] = Acc[n-1] + x[n] - x[n - WINDOW_LEN]
            reg signed [ACC_WIDTH-1:0] win_acc_i;
            reg signed [ACC_WIDTH-1:0] win_acc_q;
            reg        [ACC_WIDTH-1:0] inst_power; // |I| + |Q| マンハッタン距離高速近似

            wire [ACC_WIDTH-1:0] abs_i = win_acc_i[ACC_WIDTH-1] ? (~win_acc_i + 1'b1) : win_acc_i;
            wire [ACC_WIDTH-1:0] abs_q = win_acc_q[ACC_WIDTH-1] ? (~win_acc_q + 1'b1) : win_acc_q;

            always @(posedge clk or negedge rst_n) begin
                if (!rst_n || !stream_en) begin
                    win_acc_i  <= 0;
                    win_acc_q  <= 0;
                    inst_power <= 0;
                end else begin
                    win_acc_i  <= win_acc_i + {{(ACC_WIDTH-16){i_trunc[15]}}, i_trunc}
                                            - {{(ACC_WIDTH-16){delay_line_i[WINDOW_LEN-1][15]}}, delay_line_i[WINDOW_LEN-1]};
                    win_acc_q  <= win_acc_q + {{(ACC_WIDTH-16){q_trunc[15]}}, q_trunc}
                                            - {{(ACC_WIDTH-16){delay_line_q[WINDOW_LEN-1][15]}}, delay_line_q[WINDOW_LEN-1]};
                    inst_power <= abs_i + abs_q;
                end
            end

            assign node_burst_hit[ch] = (inst_power > power_threshold);
        end
    endgenerate

    // 全チャネル同時計数（コインシデンス）＆不応期（Dead-time）制御
    integer k;
    reg [7:0]  active_hits;
    reg [15:0] deadtime_cnt;

    always @(posedge clk or negedge rst_n) begin
        if (!rst_n) begin
            burst_trigger_out  <= 1'b0;
            event_timestamp    <= 64'd0;
            event_node_mask    <= {NUM_NODES{1'b0}};
            event_adc_snapshot <= {(NUM_NODES*DATA_WIDTH){1'b0}};
            deadtime_cnt       <= 16'd0;
        end else begin
            burst_trigger_out <= 1'b0;
            if (deadtime_cnt > 16'd0) begin
                deadtime_cnt <= deadtime_cnt - 1'b1;
            end else if (stream_en) begin
                active_hits = 8'd0;
                for (k = 0; k < NUM_NODES; k = k + 1) begin
                    if (node_burst_hit[k]) active_hits = active_hits + 1'b1;
                end

                if (active_hits >= COINCIDENCE_MIN) begin
                    burst_trigger_out  <= 1'b1;
                    event_timestamp    <= timestamp_cnt;
                    event_node_mask    <= node_burst_hit;
                    event_adc_snapshot <= adc_array_in;
                    deadtime_cnt       <= deadtime_cycles; // 多重トリガ防止のため不応期セット
                end
            end
        end
    end
endmodule

```

### 8.2 AXI4-Lite レジスタ & AXI4-Stream DMA ラッパー (`gw_detector_axi_wrapper.v`)

* **レジスタマップ**:

  * `0x00`: `CTRL_REG` (`bit[0]`: `stream_en`, `bit[1]`: `counter_clear`)

  * `0x04`: `THRESHOLD_REG` (`[31:0]`: `power_threshold`)

  * `0x08`: `DEADTIME_REG` (`[15:0]`: `deadtime_cycles`)

  * `0x0C`: `EVENT_CNT_REG` (`[31:0]`: `total_gw_events_captured`, RO)

* **128-bit DMAパケットフォーマット**: `[127:64]` 64-bit タイムスタンプ | `[63:48]` 16-bit ノードヒットマスク | `[47:0]` 48-bit ADC波形スナップショット（Ch0〜Ch2）

```
`timescale 1ns / 1ps

module gw_detector_axi_wrapper #(
    parameter integer NUM_NODES  = 4,
    parameter integer DATA_WIDTH = 16
)(
    input  wire                                   aclk,
    input  wire                                   aresetn,

    // 1. AXI4-Lite Slave Interface (制御・ステータスレジスタ)
    input  wire [4:0]                             s_axi_awaddr,
    input  wire                                   s_axi_awvalid,
    output reg                                    s_axi_awready,
    input  wire [31:0]                            s_axi_wdata,
    input  wire [3:0]                             s_axi_wstrb,
    input  wire                                   s_axi_wvalid,
    output reg                                    s_axi_wready,
    output reg  [1:0]                             s_axi_bresp,
    output reg                                    s_axi_bvalid,
    input  wire                                   s_axi_bready,
    input  wire [4:0]                             s_axi_araddr,
    input  wire                                   s_axi_arvalid,
    output reg                                    s_axi_arready,
    output reg  [31:0]                            s_axi_rdata,
    output reg  [1:0]                             s_axi_rresp,
    output reg                                    s_axi_rvalid,
    input  wire                                   s_axi_rready,

    // 2. AXI4-Stream Master Interface (DMA高速イベント転送)
    output reg  [127:0]                           m_axis_tdata,
    output reg                                    m_axis_tvalid,
    input  wire                                   m_axis_tready,
    output reg                                    m_axis_tlast,

    // 3. 高速ADC / NCO 物理入力ポート
    input  wire signed [NUM_NODES*DATA_WIDTH-1:0] adc_array_in,
    input  wire signed [DATA_WIDTH-1:0]           lo_cos_in,
    input  wire signed [DATA_WIDTH-1:0]           lo_sin_in
);

    reg [31:0] reg_ctrl;
    reg [31:0] reg_threshold;
    reg [31:0] reg_deadtime;
    reg [31:0] reg_event_cnt;

    // AXI4-Lite 書き込みロジック
    always @(posedge aclk or negedge aresetn) begin
        if (!aresetn) begin
            s_axi_awready <= 1'b0;
            s_axi_wready  <= 1'b0;
            s_axi_bvalid  <= 1'b0;
            s_axi_bresp   <= 2'b00;
            reg_ctrl      <= 32'h0000_0000;
            reg_threshold <= 32'd150000;
            reg_deadtime  <= 32'd500;
        end else begin
            if (!s_axi_awready && s_axi_awvalid && s_axi_wvalid) begin
                s_axi_awready <= 1'b1;
                s_axi_wready  <= 1'b1;
                case (s_axi_awaddr[4:2])
                    3'h0: reg_ctrl      <= s_axi_wdata;
                    3'h1: reg_threshold <= s_axi_wdata;
                    3'h2: reg_deadtime  <= s_axi_wdata;
                    default: ;
                endcase
            end else begin
                s_axi_awready <= 1'b0;
                s_axi_wready  <= 1'b0;
            end

            if (s_axi_awready && s_axi_wready) begin
                s_axi_bvalid <= 1'b1;
                s_axi_bresp  <= 2'b00;
            end else if (s_axi_bvalid && s_axi_bready) begin
                s_axi_bvalid <= 1'b0;
            end
        end
    end

    // AXI4-Lite 読み出しロジック
    always @(posedge aclk or negedge aresetn) begin
        if (!aresetn) begin
            s_axi_arready <= 1'b0;
            s_axi_rvalid  <= 1'b0;
            s_axi_rresp   <= 2'b00;
            s_axi_rdata   <= 32'd0;
        end else begin
            if (!s_axi_arready && s_axi_arvalid) begin
                s_axi_arready <= 1'b1;
                s_axi_rvalid  <= 1'b1;
                s_axi_rresp   <= 2'b00;
                case (s_axi_araddr[4:2])
                    3'h0: s_axi_rdata <= reg_ctrl;
                    3'h1: s_axi_rdata <= reg_threshold;
                    3'h2: s_axi_rdata <= reg_deadtime;
                    3'h3: s_axi_rdata <= reg_event_cnt;
                    default: s_axi_rdata <= 32'hDEAD_BEEF;
                endcase
            end else begin
                s_axi_arready <= 1'b0;
                if (s_axi_rvalid && s_axi_rready)
                    s_axi_rvalid <= 1'b0;
            end
        end
    end

    wire                 burst_trig;
    wire [63:0]          ev_ts;
    wire [NUM_NODES-1:0] ev_mask;
    wire [63:0]          ev_adc;

    continuous_sliding_gw_detector #(
        .NUM_NODES       (NUM_NODES),
        .DATA_WIDTH      (DATA_WIDTH),
        .ACC_WIDTH       (32),
        .WINDOW_LEN      (64),
        .COINCIDENCE_MIN (3)
    ) u_sliding_core (
        .clk                (aclk),
        .rst_n              (aresetn & ~reg_ctrl[1]),
        .stream_en          (reg_ctrl[0]),
        .adc_array_in       (adc_array_in),
        .lo_cos_in          (lo_cos_in),
        .lo_sin_in          (lo_sin_in),
        .power_threshold    (reg_threshold),
        .deadtime_cycles    (reg_deadtime[15:0]),
        .timestamp_cnt      (),
        .burst_trigger_out  (burst_trig),
        .event_timestamp    (ev_ts),
        .event_node_mask    (ev_mask),
        .event_adc_snapshot (ev_adc)
    );

    // AXI4-Stream パケット化＆DMAハンドシェイク制御
    always @(posedge aclk or negedge aresetn) begin
        if (!aresetn || reg_ctrl[1]) begin
            m_axis_tvalid <= 1'b0;
            m_axis_tdata  <= 128'd0;
            m_axis_tlast  <= 1'b0;
            reg_event_cnt <= 32'd0;
        end else begin
            if (burst_trig) begin
                m_axis_tdata  <= {ev_ts, {12'd0, ev_mask}, ev_adc[47:0]};
                m_axis_tvalid <= 1'b1;
                m_axis_tlast  <= 1'b1;
                reg_event_cnt <= reg_event_cnt + 1'b1;
            end else if (m_axis_tvalid && m_axis_tready) begin
                m_axis_tvalid <= 1'b0;
                m_axis_tlast  <= 1'b0;
            end
        end
    end
endmodule

```

### 8.3 RFSoC ダイレクトRFサンプリング接続ラッパー (`rfsoc_direct_rf_wrapper.v`)

Zynq UltraScale+ RFSoC内蔵の RF Data Converter IP（4 GSPS RF-ADC × 4チャネル、内蔵デジタルダウンコンバータDDCでI/Q分離・デシメーション済み）を、検出器コアおよびDRAGパルスDACへ直結するラッパーです。

```
`timescale 1ns / 1ps

module rfsoc_direct_rf_wrapper #(
    parameter integer NUM_NODES = 4
)(
    // RF Data Converter 出力クロック (500 MHz: 4 GSPS / 8xデシメーション)
    input  wire         rf_adc_clk,
    input  wire         rf_adc_aresetn,
    input  wire         rf_dac_clk,
    input  wire         rf_dac_aresetn,

    // RF-ADC AXI4-Stream 入力 (内蔵DDCでI/Q復調済み, 各Ch 32-bit = {Q[15:0], I[15:0]})
    input  wire [31:0]  m00_axis_tdata,
    input  wire         m00_axis_tvalid,
    output wire         m00_axis_tready,

    input  wire [31:0]  m01_axis_tdata,
    input  wire         m01_axis_tvalid,
    output wire         m01_axis_tready,

    input  wire [31:0]  m02_axis_tdata,
    input  wire         m02_axis_tvalid,
    output wire         m02_axis_tready,

    input  wire [31:0]  m03_axis_tdata,
    input  wire         m03_axis_tvalid,
    output wire         m03_axis_tready,

    // RF-DAC AXI4-Stream 出力 (トランズモン量子ビット DRAGパルス駆動用)
    output wire [31:0]  s00_axis_tdata,
    output wire         s00_axis_tvalid,
    input  wire         s00_axis_tready,

    // Zynq PS 接続用 AXI4-Lite & AXI DMA インターフェース
    input  wire [4:0]   s_axi_awaddr,
    input  wire         s_axi_awvalid,
    output wire         s_axi_awready,
    input  wire [31:0]  s_axi_wdata,
    input  wire [3:0]   s_axi_wstrb,
    input  wire         s_axi_wvalid,
    output wire         s_axi_wready,
    output wire [1:0]   s_axi_bresp,
    output wire         s_axi_bvalid,
    input  wire         s_axi_bready,
    input  wire [4:0]   s_axi_araddr,
    input  wire         s_axi_arvalid,
    output wire         s_axi_arready,
    output wire [31:0]  s_axi_rdata,
    output wire [1:0]   s_axi_rresp,
    output wire         s_axi_rvalid,
    input  wire         s_axi_rready,

    output wire [127:0] m_axis_dma_tdata,
    output wire         m_axis_dma_tvalid,
    input  wire         m_axis_dma_tready,
    output wire         m_axis_dma_tlast
);

    assign m00_axis_tready = 1'b1;
    assign m01_axis_tready = 1'b1;
    assign m02_axis_tready = 1'b1;
    assign m03_axis_tready = 1'b1;

    wire signed [63:0] adc_packed_bus = {
        m03_axis_tdata[15:0],
        m02_axis_tdata[15:0],
        m01_axis_tdata[15:0],
        m00_axis_tdata[15:0]
    };

    wire signed [15:0] unity_cos = 16'sd32767;
    wire signed [15:0] zero_sin  = 16'sd0;

    gw_detector_axi_wrapper #(
        .NUM_NODES  (NUM_NODES),
        .DATA_WIDTH (16)
    ) u_gw_axi_core (
        .aclk          (rf_adc_clk),
        .aresetn       (rf_adc_aresetn),
        .s_axi_awaddr  (s_axi_awaddr),
        .s_axi_awvalid (s_axi_awvalid),
        .s_axi_awready (s_axi_awready),
        .s_axi_wdata   (s_axi_wdata),
        .s_axi_wstrb   (s_axi_wstrb),
        .s_axi_wvalid  (s_axi_wvalid),
        .s_axi_wready  (s_axi_wready),
        .s_axi_bresp   (s_axi_bresp),
        .s_axi_bvalid  (s_axi_bvalid),
        .s_axi_bready  (s_axi_bready),
        .s_axi_araddr  (s_axi_araddr),
        .s_axi_arvalid (s_axi_arvalid),
        .s_axi_arready (s_axi_arready),
        .s_axi_rdata   (s_axi_rdata),
        .s_axi_rresp   (s_axi_rresp),
        .s_axi_rvalid  (s_axi_rvalid),
        .s_axi_rready  (s_axi_rready),
        .m_axis_tdata  (m_axis_dma_tdata),
        .m_axis_tvalid (m_axis_dma_tvalid),
        .m_axis_tready (m_axis_dma_tready),
        .m_axis_tlast  (m_axis_dma_tlast),
        .adc_array_in  (adc_packed_bus),
        .lo_cos_in     (unity_cos),
        .lo_sin_in     (zero_sin)
    );

    wire signed [15:0] drag_i_sig, drag_q_sig;
    drag_pulse_generator #(
        .DATA_WIDTH(16)
    ) u_rf_drag_dac (
        .clk       (rf_dac_clk),
        .rst_n     (rf_dac_aresetn),
        .trig_in   (m_axis_dma_tvalid),
        .drag_beta (8'sd32),
        .dac_i_out (drag_i_sig),
        .dac_q_out (drag_q_sig),
        .busy      ()
    );

    assign s00_axis_tdata  = {drag_q_sig, drag_i_sig};
    assign s00_axis_tvalid = 1'b1;
endmodule

```

## 9. Vivado 合成制約（XDC）・ブロックデザイン・バッチビルド・ホストDAQ

### 9.1 Vivado タイミング・物理制約ファイル (`gw_detector_timing.xdc`)

実機実装（UltraScale+ / RFSoC）におけるタイミング収束性を考慮し、$500\text{ MHz}$（周期 $2.0\text{ ns}$）の2並列スーパーサンプリング（実質 $1.0\text{ GSPS}$ スループット）を基準とした制約設定です。

```
# ==============================================================================
# Vivado Timing & Physical Constraints (XDC)
# Target: Zynq UltraScale+ / RFSoC (DSP48E2 Pipeline Optimization)
# ==============================================================================

# 1. メインサンプリング・AXIクロック定義
# 実機推奨: 500MHz (2.000 ns) x 2並列インターリーブ = 1.0 GSPS スループット
create_clock -period 2.000 -name clk_adc_axis [get_ports aclk]
# ※ 1.0GHz 単相シミュレーション/実験用: create_clock -period 1.000 -name clk_adc_axis [get_ports aclk]

# 2. クロック不確定性（ジッタ・スキューマージン）
set_clock_uncertainty -setup 0.080 [get_clocks clk_adc_axis]
set_clock_uncertainty -hold  0.030 [get_clocks clk_adc_axis]

# 3. 高速ADC入力ポートの入出力遅延制約 (LVDS / JESD204B PHY からのパス)
set_input_delay -clock [get_clocks clk_adc_axis] -max 0.450 [get_ports {adc_array_in[*] lo_cos_in[*] lo_sin_in[*]}]
set_input_delay -clock [get_clocks clk_adc_axis] -min 0.150 [get_ports {adc_array_in[*] lo_cos_in[*] lo_sin_in[*]}]

# 4. 非同期リセットのフォルスパス設定
set_false_path -from [get_ports aresetn]

# 5. DSP48E2 スライスの強制推論とレジスタパッキング最適化
set_property USE_DSP yes [get_cells -hierarchical -filter {NAME =~ *mult_i_reg* || NAME =~ *mult_q_reg*}]

# 6. スライディング窓シフトレジスタ(SRL)の配置近接制約 (Pblock)
create_pblock pblock_gw_dsp_core
add_cells_to_pblock [get_pblocks pblock_gw_dsp_core] [get_cells u_sliding_core]
resize_pblock [get_pblocks pblock_gw_dsp_core] -add {SLICE_X40Y120:SLICE_X79Y179 DSP48E2_X6Y48:DSP48E2_X11Y71}

```

### 9.2 Vivado ブロックデザイン自動構築TCLスクリプト (`create_bd_rfsoc_gw.tcl`)

Zynq UltraScale+ MPSoC (PS)、RF Data Converter (4 GSPS ADC×4 / DAC×1)、AXI DMA (128-bit S2MM)、AXI SmartConnect、およびユーザーRTLモジュール `rfsoc_direct_rf_wrapper` をIPインテグレータ上で自動生成・結線し、トップラッパー（`.v`）を生成するスクリプトです。

```
# ==============================================================================
# Vivado Block Design Automation TCL Script for RFSoC GW Detector
# Target: Zynq UltraScale+ RFSoC (xczu28dr-ffvg1517-2-e / ZCU111)
# ==============================================================================

set bd_name "system_gw_rfsoc"
create_bd_design $bd_name

# ------------------------------------------------------------------------------
# 1. IPコアおよびRTLモジュールのインスタンス化
# ------------------------------------------------------------------------------
# Zynq UltraScale+ MPSoC (PS)
create_bd_cell -type ip -vlnv xilinx.com:ip:zynq_ultra_ps_e:3.5 zynq_ps
apply_bd_automation -rule xilinx.com:bd_rule:zynq_ultra_ps_e \
    -config {apply_board_preset "1"} [get_bd_cells zynq_ps]

# PSのHP0 (High Performance Slave) と HPM0_FPD (Master) を有効化
set_property -dict [list \
    CONFIG.PSU__USE__M_AXI_GP0 {1} \
    CONFIG.PSU__USE__S_AXI_GP2 {1} \
    CONFIG.PSU__SAXIGP2__DATA_WIDTH {128} \
] [get_bd_cells zynq_ps]

# RF Data Converter IP (ADC Tile 0: 4ch @ 4GSPS, 8x Decimation -> 500MHz AXIS)
create_bd_cell -type ip -vlnv xilinx.com:ip:usp_rf_data_converter:2.6 usp_rf_data_converter_0
set_property -dict [list \
    CONFIG.ADC0_Enable {1} \
    CONFIG.ADC0_Sampling_Rate {4.0} \
    CONFIG.ADC0_Decimation_Mode {8} \
    CONFIG.ADC0_Mixer_Mode {0} \
    CONFIG.ADC0_Outclk_Freq {500.000} \
    CONFIG.ADC1_Enable {1} \
    CONFIG.ADC1_Sampling_Rate {4.0} \
    CONFIG.ADC1_Decimation_Mode {8} \
    CONFIG.ADC2_Enable {1} \
    CONFIG.ADC2_Sampling_Rate {4.0} \
    CONFIG.ADC2_Decimation_Mode {8} \
    CONFIG.ADC3_Enable {1} \
    CONFIG.ADC3_Sampling_Rate {4.0} \
    CONFIG.ADC3_Decimation_Mode {8} \
    CONFIG.DAC0_Enable {1} \
    CONFIG.DAC0_Sampling_Rate {4.0} \
    CONFIG.DAC0_Interpolation_Mode {8} \
] [get_bd_cells usp_rf_data_converter_0]

# AXI DMA IP (S2MM: 128-bit ストリーム受信専用、Scatter-Gather無効)
create_bd_cell -type ip -vlnv xilinx.com:ip:axi_dma:7.1 axi_dma_0
set_property -dict [list \
    CONFIG.c_include_mm2s {0} \
    CONFIG.c_include_sg {0} \
    CONFIG.c_s_axis_s2mm_tdata_width {128} \
    CONFIG.c_m_axi_s2mm_data_width {128} \
    CONFIG.c_sg_length_width {23} \
] [get_bd_cells axi_dma_0]

# Processor System Reset (RF-ADC 500MHzドメイン用)
create_bd_cell -type ip -vlnv xilinx.com:ip:proc_sys_reset:5.0 rst_rf_adc_500m

# ユーザーRTLモジュールの追加 (Module Reference)
create_bd_cell -type module -reference rfsoc_direct_rf_wrapper gw_detector_top_0

# ------------------------------------------------------------------------------
# 2. クロックおよびリセット配線
# ------------------------------------------------------------------------------
# RF-ADC 出力クロック (clk_adc0 = 500MHz) をシステム全体の高速クロックとして使用
connect_bd_net [get_bd_pins usp_rf_data_converter_0/clk_adc0] \
    [get_bd_pins gw_detector_top_0/rf_adc_clk] \
    [get_bd_pins gw_detector_top_0/rf_dac_clk] \
    [get_bd_pins axi_dma_0/m_axi_s2mm_aclk] \
    [get_bd_pins zynq_ps/saxihp0_fpd_aclk] \
    [get_bd_pins rst_rf_adc_500m/slowest_sync_clk]

# PS リセット出力を proc_sys_reset へ接続
connect_bd_net [get_bd_pins zynq_ps/pl_resetn0] [get_bd_pins rst_rf_adc_500m/ext_reset_in]
connect_bd_net [get_bd_pins rst_rf_adc_500m/peripheral_aresetn] \
    [get_bd_pins gw_detector_top_0/rf_adc_aresetn] \
    [get_bd_pins gw_detector_top_0/rf_dac_aresetn]

# ------------------------------------------------------------------------------
# 3. AXI4-Stream 高速データパス結線 (RF-ADC -> RTL -> AXI DMA)
# ------------------------------------------------------------------------------
connect_bd_intf_net [get_bd_intf_pins usp_rf_data_converter_0/m00_axis] [get_bd_intf_pins gw_detector_top_0/m00_axis]
connect_bd_intf_net [get_bd_intf_pins usp_rf_data_converter_0/m01_axis] [get_bd_intf_pins gw_detector_top_0/m01_axis]
connect_bd_intf_net [get_bd_intf_pins usp_rf_data_converter_0/m02_axis] [get_bd_intf_pins gw_detector_top_0/m02_axis]
connect_bd_intf_net [get_bd_intf_pins usp_rf_data_converter_0/m03_axis] [get_bd_intf_pins gw_detector_top_0/m03_axis]

# DRAGパルス RF-DAC 出力結線
connect_bd_intf_net [get_bd_intf_pins gw_detector_top_0/s00_axis] [get_bd_intf_pins usp_rf_data_converter_0/s00_axis]

# 128-bit イベントパケット -> AXI DMA S2MM 結線
connect_bd_intf_net [get_bd_intf_pins gw_detector_top_0/m_axis_dma] [get_bd_intf_pins axi_dma_0/S_AXIS_S2MM]

# ------------------------------------------------------------------------------
# 4. AXI4-Lite 制御バス & AXI4 HPメモリバスの自動配線 (Connection Automation)
# ------------------------------------------------------------------------------
apply_bd_automation -rule xilinx.com:bd_rule:axi4 -config { \
    Clk_master {/zynq_ps/pl_clk0 (100 MHz)} \
    Clk_slave {/usp_rf_data_converter_0/clk_adc0 (500 MHz)} \
    Clk_xbar {/zynq_ps/pl_clk0 (100 MHz)} \
    Master {/zynq_ps/M_AXI_HPM0_FPD} \
    Slave {/gw_detector_top_0/s_axi} \
    ddr_seg {Auto} \
    intc_ip {New AXI SmartConnect} \
    master_apm {0} \
} [get_bd_intf_pins gw_detector_top_0/s_axi]

apply_bd_automation -rule xilinx.com:bd_rule:axi4 -config { \
    Clk_master {/zynq_ps/pl_clk0 (100 MHz)} \
    Clk_slave {/usp_rf_data_converter_0/clk_adc0 (500 MHz)} \
    Clk_xbar {/zynq_ps/pl_clk0 (100 MHz)} \
    Master {/zynq_ps/M_AXI_HPM0_FPD} \
    Slave {/axi_dma_0/S_AXI_LITE} \
    ddr_seg {Auto} \
    intc_ip {/axi_smc} \
    master_apm {0} \
} [get_bd_intf_pins axi_dma_0/S_AXI_LITE]

apply_bd_automation -rule xilinx.com:bd_rule:axi4 -config { \
    Clk_master {/zynq_ps/pl_clk0 (100 MHz)} \
    Clk_slave {/zynq_ps/pl_clk0 (100 MHz)} \
    Clk_xbar {/zynq_ps/pl_clk0 (100 MHz)} \
    Master {/zynq_ps/M_AXI_HPM0_FPD} \
    Slave {/usp_rf_data_converter_0/s_axi} \
    ddr_seg {Auto} \
    intc_ip {/axi_smc} \
    master_apm {0} \
} [get_bd_intf_pins usp_rf_data_converter_0/s_axi]

apply_bd_automation -rule xilinx.com:bd_rule:axi4 -config { \
    Clk_master {/usp_rf_data_converter_0/clk_adc0 (500 MHz)} \
    Clk_slave {/usp_rf_data_converter_0/clk_adc0 (500 MHz)} \
    Clk_xbar {/usp_rf_data_converter_0/clk_adc0 (500 MHz)} \
    Master {/axi_dma_0/M_AXI_S2MM} \
    Slave {/zynq_ps/S_AXI_HP0_FPD} \
    ddr_seg {Auto} \
    intc_ip {New AXI SmartConnect} \
    master_apm {0} \
} [get_bd_intf_pins zynq_ps/S_AXI_HP0_FPD]

# ------------------------------------------------------------------------------
# 5. アドレスマップ割り当て・デザイン検証・トップラッパー生成
# ------------------------------------------------------------------------------
assign_bd_address
regenerate_bd_layout
validate_bd_design
save_bd_design

make_wrapper -files [get_files ${bd_name}.bd] -top
add_files -norecurse [glob -nocomplain */sources_1/bd/${bd_name}/hdl/${bd_name}_wrapper.v]
set_property top ${bd_name}_wrapper [current_fileset]
update_compile_order -fileset sources_1

puts "SUCCESS: Block Design '${bd_name}' generated and validated!"

```

### 9.3 Vivado バッチビルド用 TCL スクリプト (`build_gw_rfsoc.tcl`)

```
# ==============================================================================
# Vivado Batch Build Script for SAW-Multiferroic GW Detector (RFSoC)
# Usage: vivado -mode batch -source build_gw_rfsoc.tcl
# ==============================================================================

set proj_name   "saw_gw_rfsoc_proj"
set build_dir   "./build_vivado"
set target_part "xczu28dr-ffvg1517-2-e" ;# ZCU111 RFSoC
set top_module  "rfsoc_direct_rf_wrapper"

file mkdir $build_dir
create_project -force $proj_name $build_dir -part $target_part

# 1. Verilog RTL ソースファイルの追加
add_files -norecurse [list \
    ./rtl/qnd_magnon_readout_ctrl.v \
    ./rtl/drag_pulse_generator.v \
    ./rtl/continuous_sliding_gw_detector.v \
    ./rtl/gw_detector_axi_wrapper.v \
    ./rtl/rfsoc_direct_rf_wrapper.v \
]

# 2. XDC タイミング制約ファイルの追加
add_files -fileset constrs_1 -norecurse ./xdc/gw_detector_timing.xdc

set_property top $top_module [current_fileset]
update_compile_order -fileset sources_1

# 3. 論理合成 (OOCモード)
synth_design -top $top_module -part $target_part -mode out_of_context \
    -directive PerformanceOptimized -retiming

write_checkpoint -force $build_dir/post_synth.dcp
report_timing_summary -file $build_dir/post_synth_timing.rpt

# 4. 配置・物理最適化・配線
opt_design -directive Explore
place_design -directive Explore
phys_opt_design -directive AggressiveExplore
route_design -directive Explore
phys_opt_design -directive AggressiveExplore

write_checkpoint -force $build_dir/post_route.dcp
report_timing_summary -file $build_dir/post_route_timing.rpt
report_utilization -file $build_dir/post_route_util.rpt

# 5. タイミング違反チェック
set wns [get_property SLACK [get_timing_paths -max_paths 1 -nworst 1 -setup]]
puts "========================================================"
puts " BUILD COMPLETE | Worst Negative Slack (WNS): $wns ns"
puts "========================================================"

if {$wns < 0.0} {
    puts "WARNING: Timing constraints were not fully met. Check post_route_timing.rpt."
} else {
    # write_bitstream -force $build_dir/${proj_name}.bit
    puts "SUCCESS: Timing closed cleanly!"
}

```

### 9.4 ホスト側制御・DMAデータ解析スクリプト (`gw_host_daq.py`)

```
import time
import struct
import numpy as np

try:
    from pynq import Overlay, allocate
    HAS_PYNQ = True
except ImportError:
    HAS_PYNQ = False

# レジスタオフセット定義 (gw_detector_axi_wrapper.v と一致)
REG_CTRL      = 0x00  # bit0: stream_en, bit1: counter_clear
REG_THRESHOLD = 0x04  # 32-bit power threshold
REG_DEADTIME  = 0x08  # 16-bit deadtime cycles
REG_EVENT_CNT = 0x0C  # 32-bit captured event count (RO)

def decode_128bit_packet(word_low, word_high):
    """
    128-bit DMAパケットのデコード:
    [127:64] Timestamp (64-bit)
    [63:48]  Node Hit Mask (16-bit)
    [47:0]   ADC Snapshot Ch0, Ch1, Ch2 (各16-bit符号付き)
    """
    timestamp = word_high
    node_mask = (word_low >> 48) & 0x000F
    adc_ch0 = struct.unpack('<h', struct.pack('<H', word_low & 0xFFFF))[0]
    adc_ch1 = struct.unpack('<h', struct.pack('<H', (word_low >> 16) & 0xFFFF))[0]
    adc_ch2 = struct.unpack('<h', struct.pack('<H', (word_low >> 32) & 0xFFFF))[0]
    return timestamp, node_mask, (adc_ch0, adc_ch1, adc_ch2)

def run_daq_session(bitstream_path="saw_gw_rfsoc.bit", threshold=150000, deadtime=500, num_events=10):
    if not HAS_PYNQ:
        print("[SIMULATION MODE] PYNQライブラリ未検出のためパケットデコード単体テストを実行します。")
        dummy_high = 0x0000000100002710
        dummy_low  = (0x000F << 48) | (4120 << 32) | (4050 << 16) | 4100
        ts, mask, adcs = decode_128bit_packet(dummy_low, dummy_high)
        print(f"Decoded Event -> Timestamp: {ts * 2.0:.1f} ns | Node Mask: {mask:04b} | ADC(Ch0..2): {adcs}")
        return

    # 1. オーバーレイのロードとIPハンドル取得
    ol = Overlay(bitstream_path)
    gw_ip = ol.gw_detector_axi_wrapper_0
    dma   = ol.axi_dma_0

    # 2. DMA受信バッファ確保 (1パケット = 128-bit = uint64 x 2)
    rx_buffer = allocate(shape=(num_events, 2), dtype=np.uint64)

    # 3. 検出器のリセットとパラメータ設定
    gw_ip.write(REG_CTRL, 0x02)  # counter_clear = 1
    time.sleep(0.001)
    gw_ip.write(REG_CTRL, 0x00)
    gw_ip.write(REG_THRESHOLD, threshold)
    gw_ip.write(REG_DEADTIME, deadtime)

    print(f"=== 重力波バースト連続観測開始 (Threshold={threshold}, Deadtime={deadtime} cycles) ===")
    
    # 4. DMA受信転送開始 & ストリーミング有効化
    dma.recvchannel.transfer(rx_buffer)
    gw_ip.write(REG_CTRL, 0x01)  # stream_en = 1

    # 指定イベント数の捕捉完了まで待機
    dma.recvchannel.wait()
    gw_ip.write(REG_CTRL, 0x00)  # stream_en = 0

    total_hw_events = gw_ip.read(REG_EVENT_CNT)
    print(f"観測完了: ハードウェア捕捉総数 = {total_hw_events} イベント")

    # 5. イベント解析とCSV出力
    with open("gw_burst_events.csv", "w") as f:
        f.write("Event_ID,Timestamp_ns,Node_Mask,ADC_Ch0,ADC_Ch1,ADC_Ch2\n")
        for idx in range(num_events):
            ts, mask, adcs = decode_128bit_packet(int(rx_buffer[idx, 0]), int(rx_buffer[idx, 1]))
            ts_ns = ts * 2.0  # 500 MHzクロック = 2.0 ns/tick
            print(f"[{idx:02d}] Time: {ts_ns:12.1f} ns | Mask: {mask:04b} | ADCs: {adcs}")
            f.write(f"{idx},{ts_ns:.1f},{mask:04b},{adcs[0]},{adcs[1]},{adcs[2]}\n")

    rx_buffer.freebuffer()

if __name__ == "__main__":
    run_daq_session()

```

## 10. システム技術仕様書・特許明細書 構成案

本システムは「物理デバイス（ヘテロ積層SAW・マルチフェロイック共振器）」「量子読み出し回路（QNDマグノン検出）」「デジタル信号処理（並列同時計数FPGA/RFSoCパイプライン）」の3層が不可分に結合した発明群として仕様書化・権利化できます。

### Ⅰ. 発明の名称（案）

「弾性表面波およびマルチフェロイック薄膜を用いた高周波重力波量子検出装置、量子非破壊読み出し回路、ならびに並列同時計数信号処理方法」

### Ⅱ. 特許請求の範囲（請求項の階層構成案）

| 請求項 | カテゴリ | 構成要件の骨子（クレーム・ツリー） | 
| ----- | ----- | ----- | 
| **請求項1** | 装置（独立項） | 圧電単結晶基板上に形成された弾性表面波（SAW）共振器と、前記SAW共振器の定在波腹部に積層された低損失磁性体薄膜（YIG等）およびマルチフェロイック制御薄膜（$\text{BiFeO}_3$ 等）と、前記マルチフェロイック制御薄膜への電圧印加によりフォノン－マグノン結合定数を動的にオン／オフ制御するゲート電極と、前記磁性体薄膜に励起された単一マグノン状態を分散結合により量子非破壊（QND）検出する超伝導量子ビット読み出し部と、を備える高周波重力波検出装置。 | 
| **請求項2** | デバイス構造（従属項） | 前記圧電単結晶基板が $\text{LiNbO}_3$ であり、アコースティック・バッファ層を介して単結晶YIG薄膜および擬立方晶配向 $\text{BiFeO}_3$ 薄膜がヘテロ積層され、超伝導ブラッグ反射器により $100\text{ MHz} \sim 10\text{ GHz}$ 帯のSAWフォノンを閉じ込める、請求項1記載の装置。 | 
| **請求項3** | 磁気・RF遮蔽（従属項） | 同一チップまたはパッケージ内において、前記SAW共振器および磁性体薄膜に局所バイアス磁場を印加する第1ゾーンと、高透磁率材および超伝導体からなる二重磁気シールドで覆われた超伝導量子ビットおよびDC-SQUIDを含む第2ゾーンとが空間的に分離され、前記ゲート電極配線にオンチップ・バンドストップフィルタが挿入された、請求項1または2記載の装置。 | 
| **請求項4** | 信号処理回路（独立項） | 複数のSAW－マルチフェロイック共振器ノードから出力されるSQUID読み出し信号を並列にサンプリングし、パイプライン化されたDSP乗算器およびスライディング窓移動積分器を用いて各ノードのI/Q電力を常時監視し、所定の時間窓内に所定数以上のノードで同時に閾値超過を検出した場合にのみ重力波バーストイベントとして64ビットタイムスタンプと共にDMA転送する並列同時計数信号処理回路。 | 
| **請求項5** | 量子制御（従属項） | 前記超伝導量子ビットのラムゼー干渉計測において、ガウシアン包絡線（I成分）およびその時間微分波形（Q成分）をデジタル合成するDRAGパルス発生器を備え、第2励起状態へのリークを抑制しつつ単一マグノン有無を単一ショット判別する、請求項4記載の信号処理回路。 | 
| **請求項6** | 方法（独立項） | 重力波による格子ひずみをSAWフォノンとして共振増幅するステップと、フォノン－マグノン強結合により量子状態を磁性体薄膜へ転写した後、マルチフェロイック薄膜へのゲート電圧印加により結合を遮断してマグノン数をロックするステップと、超伝導量子ビットの分散周波数シフトをSQUIDおよび並列スライディング窓検出器で同時計数判定するステップと、を含む高周波重力波検出方法。 | 

### Ⅲ. 技術仕様書（明細書・発明の詳細な説明）章立て構成

1. **技術分野**

   * 量子センシング、スピントロニクス（量子マグノニクス）、弾性表面波（SAW）デバイス、マルチフェロイック材料、およびRFSoCを用いた高速量子信号処理技術。

2. **背景技術と課題**

   * 従来のレーザー干渉計（LIGO/KAGRA等）はキロメートル規模の基線長を要し、検出帯域が $10\text{ Hz} \sim 10\text{ kHz}$ に制限される。

   * $100\text{ MHz} \sim 10\text{ GHz}$ 帯の高周波重力波（原始ブラックホール合体や初期宇宙相転移由来）をチップスケールで捉えるには、微小ひずみエネルギーの散逸抑制（高Q値化）、単一量子レベルでの非破壊読み出し、および熱雑音・宇宙線による誤検出の排除が課題。

3. **課題を解決するための手段（3つのコア技術）**

   * **第1の柱（物理・デバイス）**: $\text{LiNbO}_3$ / バッファ層 / YIG / $\text{BiFeO}_3$ のヘテロ積層による「重力波 $\rightarrow$ SAWフォノン $\rightarrow$ マグノン」のエネルギー変換と、BFOゲート電圧による結合の動的スイッチング（状態ロック機構）。

   * **第2の柱（量子読み出し・実装）**: ゾーン分離＋二重磁気シールドによる磁場アイソレーション構造と、DRAGパルス＋ラムゼー干渉による単一マグノンQND測定。

   * **第3の柱（デジタルアーキテクチャ）**: RFSoCダイレクトRFサンプリングと、パイプラインDSP＋スライディング窓移動積分器による24時間トリガレス常時監視・Nノード同時計数（コインシデンス）回路。

4. **図面一覧（明細書添付図面の構成）**

   * **図1**: システム全体ブロック図（希釈冷凍機内チップ $\leftrightarrow$ RFSoC $\leftrightarrow$ ホストDAQ）

   * **図2**: SAW－YIG－$\text{BiFeO}_3$ ヘテロ積層共振器の断面構造および定在波分布図

   * **図3**: チップ内ゾーニング配置図（局所バイアス磁場領域と二重磁気シールド領域の分離・RFチョーク構造）

   * **図4**: フォノン－マグノン状態転写（真空ラビ振動）およびQND読み出しフィデリティのシミュレーション結果グラフ

   * **図5**: ラムゼー干渉シーケンスおよびDRAGパルス（I/Q波形）のタイミングチャート

   * **図6**: 連続ストリーミング・スライディング窓検出器およびNノード並列同時計数回路のRTLブロック図

   * **図7**: 128ビットDMAイベントパケットのデータフォーマット図

## 11. 出願特許明細内容（PAT2_20261008）

---

### 実際の特許出願　明細書の事例　（Deagletworks＿Crystal-ARK Labo.)

* **発明の名称**: マルチフェロイック量子統合プラットフォームおよび物理オペレーティング・システム

#### 【技術分野】
【0001】
本発明は、マルチフェロイック材料を用いた環境センシング技術に関し、特に、宇宙空間からの微小な重力波や遠隔QPUからの量子もつれ信号を検知し、ハードウェア自律的に量子プロセッサの動作を統御する半導体物理オペレーティング・システム (物理OS) およびグローバル量子通信用集積回路プラットフォームに関する。

#### 【背景技術】
【0002】
従来のコンピュータシステムは、CPU上で動作するソフトウェアOSによって制御されており、ハードウェアの物理的状態や外部環境の変化をリアルタイムかつ直接的に検知・制御する機構は備えていなかった。また、重力波のような極めて微弱な時空の歪みを常温・オンチップで検知することは従来技術では不可能であった。さらに、異なる量子プロセッサ (QPU) 間での直接的な量子通信路の確立も大きな課題であり、一般的な量子エンタングルメント通信技術では光ファイバー等の物理的な伝達物質を介する通信が限界であった。

#### 【先行技術文献】
【特許文献】
【0003】
* 【特許文献1】特表2018-509777号公報
* 【特許文献2】特開2017-017699号公報
* 【特許文献3】再表2004/079059号公報

#### 【発明の概要】
【発明が解決しようとする課題】
【0004】
本発明は、上記従来の課題を解決するためになされたものであり、強誘電性と強磁性を同時に呈する単結晶マルチフェロイック膜を最上部に積層し、該膜を表面弾性波(SAW) 送受信機 (トランシーバー)として機能させることで、微小な重力波、環境電磁波動、および遠隔QPUからの量子もつれ通信信号を検知・送出し、ソフトウェアOSを介さずハードウェアレベルで強誘電強磁性体ネットワークプロセッサFNPUの動作を自律統御(割り込み、リセット、再構成) する物理オペレーティング・システムを提供することを目的とする。

【0005】
さらに、本発明は、光ファイバー等の物理的な伝達物質を介する通信に限定される従来の量子エンタングルメント通信技術の限界を打破し、伝達物質を必要としない自由空間(無線)を介した量子計算機装置間通信を、マルチフェロイックSAW送受信集積回路によって提供することを目的とする。

【0006】
また、電磁波(横波) だけでなく重力波(縦波)をも情報キャリアとして活用し、これら複合的な物理波動と共振・通信する技術を提供する。

#### 【課題を解決するための手段】
【0007】
上記目的を達成するため、本発明のマルチフェロイック量子統合プラットフォームは、下層の量子格子アレイおよび中層の光同期システム層のさらに最上部に積層され、強誘電性と強磁性を同時に呈する単結晶マルチフェロイック膜 (Divine層) を含み、当該Divine層の圧電効果および磁歪効果を利用して励振される表面弾性波 (SAW) を送受信アンテナとして機能させ、外部環境から伝播する微小な重力波および電磁界変動を動的にセンシングし、かつ遠隔QPUへ量子もつれ信号を送出する、当該センシング・送受信信号を直接、システム全体のハードウェア動作を自律統御する物理オペレーティング・システム (物理OS) の割り込み信号として伝達することを特徴とする。

【0008】
本発明は、最上層に単結晶マルチフェロイック膜 (Divine層)を備え、これを圧電効果および磁歪効果により励振される表面弾性波(SAW) 送受信回路として機能させる。このSAW送受信回路は、従来のアンテナでは検知不可能な重力波(縦波)と、環境電磁波動(横波)の双方を受信・検知可能であり、さらに遠隔QPUへ向けてこれらの物理波を送出可能に構成される。

【0009】
宇宙空間や外部環境から伝播するこれら縦波・横波成分を、本マルチフェロイック膜の圧電・磁歪結合を介してダイレクトに電圧パルスへ変換し、ハードウェア実装された物理割り込みコントローラーへ伝達する、あるいは遠隔QPUからの信号と共振する。

#### 【発明の効果】
【0010】
本発明によれば、最上層のマルチフェロイック膜が、重力波や環境波動、遠隔QPUからの通信信号をSAW共振を介して高感度かつ高速に検知・送出し、ハードウェアレベルで物理OSトリガーとして機能するため、ソフトウェアOSの介在不可能なナノ秒オーダーでの異種量子システム間同期や、環境擾乱に対する緊急回避動作(システムフリーズ、データ退避)、さらには無線によるグローバル量子通信が FNPU に対して自律的に実行可能となる。

【0011】
宇宙環境をも計算資源の一部として統合する革新的なプラットフォームが提供される。特に、本発明は、光ファイバー等を介した有線量子通信技術の限界を超越し、マルチフェロイック膜SAW送受信回路を介して、縦波(重力波) および横波 (環境電磁波)の両方を利用した、無線通信による量子計算機装置間通信という革新的な手段を提供する。ソフトウェアOSを介さないナノ秒オーダーでの自律的なハードウェア統御(割り込み、リセット、データ退避)と相まって、宇宙空間をも包含するグローバルな量子ネットワークの構築を可能にする。

#### 【図面の簡単な説明】
【0012】
* 【図1】実施形態の全体積層ブロック図 (FNPU基盤技術を示す)。
* 【図2】本発明の積層構造図(複合光キャビティ構造の例を示す)。
* 【図3】本発明の第2の実施形態に係るマルチフェロイック量子統合プラットフォームの積層ブロック図および物理OS制御フロー図

#### 【発明を実施するための形態】
【0013】
以下、図面を参照して本発明の実施形態を詳細に説明する。
図3は、本発明の第2の実施形態に係るマルチフェロイック量子統合プラットフォームの積層ブロック図および物理OS制御フロー図である。本実施形態のプラットフォームは、下から順に、CMOSロジック層 [100]、FeRAM量子アレイ層 [300]、光同期システム層 [200] (図2の対向VCSEL構造層の例)、そして最上部にDivine [400]: マルチフェロイック結晶層が積層された4層構造を有する。

【0014】
* **Divine: マルチフェロイック結晶層(最上層) [400]**: 単結晶マルチフェロイック薄膜(例: $\text{BiFeO}_3$ エピタキシャル膜)が成膜されている。この膜の表面には、くし形電極 (IDT) が形成されており、圧電効果と磁歪効果の結合により、特定の周波数の表面弾性波 (SAW) を励振・受信・送出する送受信回路(トランシーバー) として機能する。

【0015】
* **物理OS制御・通信フロー**: 図の右側に示すように、外部からの入力として「重力波(G-Wave)」、「環境電磁波動(EM Noise)」、および「遠隔QPUからの量子もつれ通信信号」が想定されており、これらがDivine層に入力されるとSAWが励振・受信される。

【0016】
同時に、このDivine層は、遠隔QPUへ向けて「量子もつれ信号 (Entanglement Signal)」を送出する双方向通信ノードとしても機能する。受信された信号は、ハードウェア実装された「物理割り込みコントローラー」へ送られ、あらかじめ設定された閾値と比較判定される。

【0017】
* **物理OS即時応答**: 判定結果が物理ハザードまたは有効な外部同期信号であると認識されると、物理OSは、ナノ秒オーダーの超高速応答処理を実行する。具体的には、「FNPU パイプライン停止 (HALT)」、「FNPU 緊急リセット(RESET)」、「物理レジスタ・フラッシュ(FLUSH)」、「緊急データ退避 (TO CRYSTAL-ARK)」といった制御ラインが直ちに活性化され、ソフトウェアOSを介さずハードウェアレベルで自律統御される。さらに、「遠隔QPUへの同期・ハンドシェイク信号」を送出し、異種量子システム間通信のノードとしても機能する。

---

### 特許請求の範囲

#### 【請求項1】
下層の量子格子アレイおよび中層の光同期システム層のさらに最上部に積層され、強誘電性と強磁性を同時に呈する単結晶マルチフェロイック膜を含み、当該マルチフェロイック膜の圧電効果および磁歪効果を利用して励振される表面弾性波 (SAW) を送受信アンテナとして機能させ、外部環境から伝播する微小な重力波、環境電磁波動、および遠隔地に存在する別の量子プロセッサ (QPU) からの量子もつれ信号を受信し、かつ当該信号を遠隔QPUへ送出し、これら送受信される物理波動と共振して、システム全体のハードウェア動作を自律統御する物理オペレーティング・システム(物理OS) の割り込み信号として伝達することを半導体集積回路製造プロセスによりモノリスに集積したことを特徴とするマルチフェロイック量子統合プラットフォーム。

#### 【請求項2】
前記マルチフェロイック膜の圧電定数および磁歪定数は、宇宙空間から伝播する重力波の予測周波数帯域と共鳴するように設計され、重力波による時空歪みを電圧パルスへ変換し、かつ重力波をキャリアとして量子情報を送出することを特徴とする、請求項1に記載のマルチフェロイック量子統合プラットフォーム。

#### 【請求項3】
前記マルチフェロイック膜 (Divine層)は、検知した環境波動エネルギーを圧電・磁歪効果を介して電気エネルギーへ変換し、当該エネルギーをシステム内の特定レジスタの電力として再利用するエネルギーハーベスティング回路を備えたことを特徴とする、請求項1に記載のマルチフェロイック量子統合プラットフォーム。

---

### 要約書

* **【課題】** 従来のコンピュータシステムは、CPU上で動作するソフトウェアOSによって制御されており、ハードウェアの物理的状態や外部環境の変化をリアルタイムかつ直接的に検知・制御する機構は備えていなかった。また、重力波のような極めて微弱な時空の歪みを常温・オンチップで検知することは従来技術では不可能であった。

* **【解決手段】** 本発明は、光ファイバー等を介した有線量子通信技術の限界を超越し、マルチフェロイック膜SAW送受信回路を介して、縦波(重力波) および横波(環境電磁波)の両方を利用した、無線通信による量子計算機装置間通信という革新的な手段を提供する。ソフトウェアOSを介さないナノ秒オーダーでの自律的なハードウェア統御(割り込み、リセット、データ退避)と相まって、宇宙空間をも包含するグローバルな量子ネットワークの構築を可能にする。

* **【選択図】** 図1

---

### 図面（構成および符号の定義）

* **【図1】実施形態の全体積層ブロック図**
  * `[400]` Divine: マルチフェロイック結晶層（強誘電体メモリベース）
  * `[300]` Qubit-FeRAM Layer（強誘電体メモリベース / TSVr-through-silicon-via）
  * `[200]` シストリックアレイおよび垂直配線層
  * `[100]` シリコンCMOSベース層

* **【図2】本発明の積層構造図 (複合光キャビティ構造を示す)**
  * 定在波電場分布／定在波の腹の位置
  * `[400]` Divine (マルチフェロイック結晶層)／上部VCSEL層
  * `[200]` 光同期システム層／下部VCSEL層／対向配置光キャビティ構造の拡大
  * `[300]` FeRAM量子格子アレイ層／ITO上部透明導電膜／光励起・同期／ITO下部透明導電膜
  * `[100]` シリコンCMOSベース層

* **【図3】本発明の第2の実施形態に係るマルチフェロイック量子統合プラットフォームの積層ブロック図および物理OS制御フロー図**
  * **積層ブロック図**: `[400]` Divine (マルチフェロイック結晶層)／`[200]` 光同期システム層／`[300]` FeRAM量子格子アレイ層／`[100]` シリコンCMOSベース層
  * **外部環境入力**: 重力波(G-Wave)、環境電磁波動(EM Noise)、遠隔QPUからの量子もつれ通信信号 $\rightarrow$ `[400]` Divine層のSAWトランシーバー $\rightarrow$ ハードウェア実装物理割り込みコントローラー
  * **物理OS制御出力**: FNPU パイプライン停止 (HALT)、FNPU 緊急リセット(RESET)、物理レジスタ・フラッシュ(FLUSH)、緊急データ退避 (TO CRYSTAL-ARK)、遠隔QPUへの同期・ハンドシェイク信号
