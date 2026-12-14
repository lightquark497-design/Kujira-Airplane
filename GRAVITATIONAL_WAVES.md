# ---

**GRAVITATIONAL\_WAVES\_INNER\_OUTER\_PRODUCTS.md**

`# Gravitational Wave Physics: Inner & Outer Products`  
`> **重力波における内積・外積：観測データ解析、幾何学的記述、時空代数 $Cl(1,3)$、およびブラックホール散乱シミュレーション**`    
`> *A comprehensive technical guide to inner and outer products in gravitational-wave physics—from matched filtering to Spacetime Algebra (STA) and wave scattering on Kerr backgrounds.*`

`---`

`## 📌 目次 / Table of Contents`  
`- [1. 観測データ解析における「内積」（信号の抽出とSNR）](#1-観測データ解析における内積信号の抽出とsnr)`  
  `- [1.1 マッチドフィルタリング（Matched Filtering）とノイズ重み付き内積](#11-マッチドフィルタリングmatched-filteringとノイズ重み付き内積)`  
  `- [1.2 S/N比（信号雑音比）の定式化](#12-sn比信号雑音比の定式化)`  
  `- [1.3 テンソル縮約（幾何学的内積と検出器応答）](#13-テンソル縮約幾何学的内積と検出器応答)`  
`- [2. 理論・幾何学における「外積」（偏極・角運動量・微分形式）](#2-理論幾何学における外積偏極角運動量微分形式)`  
  `- [2.1 四重極モーメントと外積的投影構造](#21-四重極モーメントと外積的投影構造)`  
  `- [2.2 重力波による角運動量フラックスの放出](#22-重力波による角運動量フラックスの放出)`  
  `- [2.3 微分形式（カルタン構造方程式）とウェッジ積 $\wedge$](#23-微分形式カルタン構造方程式とウェッジ積-land)`  
`- [3. 時空代数 $Cl(1,3)$ における重力波の定式化](#3-時空代数-cl13-における重力波の定式化)`  
  `- [3.1 内積（スカラー）と外積（バイベクトル）の統一](#31-内積スカラーと外積バイベクトルの統一)`  
  `- [3.2 ゲージ重力理論（GTG）：位置ゲージ場 $\bar{h}(a)$ と回転ゲージ場 $\Omega (a)$](#32-ゲージ重力理論gtg位置ゲージ場-barha-と回転ゲージ場-omegaa)`  
  `- [3.3 カー時空におけるワイル・バイベクトルと代数構造](#33-カー時空におけるワイルバイベクトルと代数構造)`  
`- [4. 数理シミュレーション：カー時空での重力波散乱・超放射・リングダウン](#4-数理シミュレーションカー時空での重力波散乱超放射リングダウン)`  
  `- [4.1 時間領域＆周波数領域シミュレーション (Python実装)](#41-時間領域周波数領域シミュレーション-python実装)`  
  `- [4.2 物理現象の解釈（QNMリングダウン、超放射、パワー則テール）](#42-物理現象の解釈qnmリングダウン超放射パワー則テール)`  
`- [5. $Cl(1,3)$ ワイル場 2+1D 時間発展ソルバ（Python実装）](#5-cl13-ワイル場-21d-時間発展ソルバpython実装)`

`---`

`## 1. 観測データ解析における「内積」（信号の抽出とSNR）`

`LIGO, Virgo, KAGRAなどのレーザー干渉計型重力波望遠鏡では、巨大な環境・量子ノイズの中から極めて微弱な重力波信号を抽出するために、関数空間およびテンソル空間における「内積（Inner Product）」が核心的役割を果たします。`

`### 1.1 マッチドフィルタリング（Matched Filtering）とノイズ重み付き内積`

`連続的な観測データ $s(t)=h(t)+n(t)$ （$h$: 重力波信号, $n$: ノイズ）から理論波形テンプレート $h(t)$ を抽出するため、周波数領域で片側ノイズパワースペクトル密度（PSD） ${S}_{n}(f)$ を重みとした**ノイズ重み付き内積（Noise-weighted Inner Product）**を定義します。`

`$$\langle s \mid h \rangle = 4 \, \text{Re} \int_{0}^{\infty} \frac{\tilde{s}(f) \tilde{h}^*(f)}{S_n(f)} \, df$$`

`この内積は、ノイズがガウス白色でない（周波数ごとに強さが異なる）環境下において、信号対雑音比を最大化するヒルベルト空間上の重み付き内積に相当します。`

`---`

`### 1.2 S/N比（信号雑音比）の定式化`

`テンプレート波形自身の自己内積から定まるノルム $\|h\| = \sqrt{\langle h \mid h \rangle}$ を用いて、最適マッチドフィルタにおけるS/N比（信号雑音比） $\rho$ は次のように表されます。`

`$$\rho = \frac{\langle s \mid h \rangle}{\|h\|}$$`

`信号 $s(t)$ がテンプレート $h(t)$ と完全に一致する場合、期待値は $\langle \rho \rangle = \|h\| = \sqrt{\langle h \mid h \rangle}$ となり、内積の大きさがそのまま検出感度に直結します。`

`---`

`### 1.3 テンソル縮約（幾何学的内積と検出器応答）`

`物理的な重力波は空間の歪みテンソル ${h}_{ij}(t)$ として伝播します。干渉計の2本の腕の方向単位ベクトルを $u,v$ とすると、検出器テンソル ${D}^{ij}$ は次のように定義されます。`

`$${D}^{ij}=\frac{1}{2}\left({{u}^{i}{u}^{j}-{v}^{i}{v}^{j}}\right)$$`

`実際に光の干渉計が位相差として記録するスカラー信号 $h(t)$ は、テンソル空間における ${D}^{ij}$ と ${h}_{ij}$ の**内積（テンソル縮約）**によって与えられます。`

`$$h(t)={D}^{ij}{h}_{ij}(t)=D:h(t)$$`

`---`

`## 2. 理論・幾何学における「外積」（偏極・角運動量・微分形式）`

`3次元空間のベクトル積（$\times$）や、一般相対性理論（4次元時空）へ拡張した微分形式のウェッジ積（外積 $\wedge$）は、重力波の伝播方向、偏極面、角運動量輸送、および時空曲率の記述に不可欠です。`

`### 2.1 四重極モーメントと外積的投影構造`

`重力波の発生源となる質量四重極モーメント ${I}_{ij}=\int\limits_{}^{}\rho (t,x)\left({{x}_{i}{x}_{j}-\frac{1}{3}{r}^{2}{\delta }_{ij}}\right){d}^{3}x$ から放出された重力波が遠方に伝わる際、波の伝播方向単位ベクトル $n$ に対して横波・トレースレス（TT）成分を取り出す投影演算子 ${P}_{ij}$ は以下のように表されます。`

`$${P}_{ij}={\delta }_{ij}-{n}_{i}{n}_{j}=-{\epsilon }_{iak}{n}^{a}{\epsilon }_{bkj}{n}^{b}（外積の2重積構造）$$`

`重力波の横波性（$n\cdot h=0$）および偏極基底（$+$ モードと $\times$ モード）は、進行方向 $n$ に直交する2つのベクトル $p,q$ （$p\times q=n$）の外積直交関係によって幾何学的に固定されます。`

`---`

`### 2.2 重力波による角運動量フラックスの放出`

`連星ブラックホール等の系が重力波を放出して軌道収縮する際、系が失う角運動量フラックス $\frac{d{J}_{i}}{dt}$ は、歪みテンソルとその時間微分の外積（反対称テンソル成分）として現れます。`

`$$\frac{d{J}_{i}}{dt}=\frac{1}{16\pi }{\epsilon }_{ijk}\int\limits_{{S}^{2}}^{}\left({{h}_{al}{\partial }_{j}{\dot{h}}_{al}-\frac{1}{2}{h}_{al}{\partial }_{l}{\dot{h}}_{aj}}\right){n}_{k}{r}^{2}d\Omega$$`

`この外積構造は、重力波が線運動量だけでなく軌道およびスピン角運動量を持ち去ることを明確に示しています。`

`---`

`### 2.3 微分形式（カルタン構造方程式）とウェッジ積 $\wedge$`

`4次元時空のテトラッド（正規直交1形式基底） ${e}^{a}$ （$a=0,1,2,3$）を用いると、時空の幾何学は1形式の外積（ウェッジ積 $\wedge$）を用いた構造方程式に集約されます。`

`- **捩率ゼロ条件 (第1構造方程式)**:`  


`$$d{e}^{a}+{\omega }_{\ b}^{a}\wedge {e}^{b}=0({\omega }_{\ b}^{a}:スピン接続1形式)$$`

`- **曲率2形式 (第2構造方程式)**:`  


`$${R}_{\ b}^{a}=d{\omega }_{\ b}^{a}+{\omega }_{\ c}^{a}\wedge {\omega }_{\ b}^{c}$$`

`線形化重力波（摂動 ${e}^{a}={\theta }^{a}+\frac{1}{2}{h}_{\ b}^{a}{\theta }^{b}$）では、2次の外積項が無視でき、曲率2形式は単に ${R}_{\ b}^{a}\approx d{\omega }_{\ b}^{a}$ となります。曲率の反対称性はウェッジ積 $\wedge$ によって自然に保証されます。`

`---`

`## 3. 時空代数 $Cl(1,3)$ における重力波の定式化`

`時空代数 $Cl(1,3)$ （Spacetime Algebra: STA）では、ベクトル $a,b$ の幾何積（Geometric Product）を通じて内積と外積が1つの代数系に統合されます。`

`### 3.1 内積（スカラー）と外積（バイベクトル）の統一`

`$$ab=a\cdot b+a\wedge b$$`

`- $a\cdot b=\frac{1}{2}(ab+ba)$ : 対称部分（スカラー、内積・計量）`  
`- $a\wedge b=\frac{1}{2}(ab-ba)$ : 反対称部分（バイベクトル、外積・有向面要素）`

`---`

`### 3.2 ゲージ重力理論（GTG）：位置ゲージ場 $\bar{h}(a)$ と回転ゲージ場 $\Omega (a)$`

`Doran & Lasenby らのゲージ重力理論（Gauge Theory Gravity）では、重力は平坦な背景時空上の2つの線型演算子で記述されます。`

`1. **位置ゲージ場 $\bar{h}(a)$**: ベクトル $a$ を局所フレームベクトルへ写す線型関数（テトラッドに対応）`  
`2. **回転ゲージ場 $\Omega (a)$**: 方向 $a$ への移動に伴うローレンツ回転の生成子（スピン接続バイベクトル）`

`共変微分 ${D}_{a}$ は、バイベクトル $\Omega (a)$ との交換子積（外積的構造）で書かれます。`

`$${D}_{a}M=a\cdot \nabla M+\Omega (a)\times M\left({A\times B=\frac{1}{2}(AB-BA)}\right)$$`

`リーマン曲率テンソル $\mathsf{R}(B)$ は、2次元面要素バイベクトル $B=a\wedge b$ を別のバイベクトルへ写す線型演算子として定義されます。`

`$$\mathsf{R}(a \land b) = \partial_a \Omega(b) - \partial_b \Omega(a) + \Omega(a) \times \Omega(b)$$`

`---`

`### 3.3 カー時空におけるワイル・バイベクトルと代数構造`

`回転ブラックホール（カー時空）のワイル曲率 $\mathsf{W}(B)$ は、擬スカラー $I={\gamma }_{0}{\gamma }_{1}{\gamma }_{2}{\gamma }_{3}$ （${I}^{2}=-1$）と主ヌルバイベクトル ${\sigma }_{r}={\gamma }_{r}{\gamma }_{0}$ を用いて、代数的に極めてシンプルに表現されます（Petrov Type D）。`

`$$\mathsf{W}(B) = -\frac{M}{2(r - I a \cos\theta)^3} \left( B + 3\sigma_r B \sigma_r \right)$$`

`複素数に類似した分母 $r-Ia\cos \theta$ は、質量 $M$ が角運動量 $a$ により擬スカラー方向に変位している幾何学的実態を示しています。`

`---`

`## 4. 数理シミュレーション：カー時空での重力波散乱・超放射・リングダウン`

`### 4.1 時間領域＆周波数領域シミュレーション (Python実装)`

`以下は、回転ブラックホール（カー時空, $M=1$）周辺における重力波パルスの散乱・QNMリングダウン、および佐々木・中村方程式に基づく超放射増幅率 ${Z}_{22}$ の周波数依存性を計算するコードです。`

```` ```python ````  
`import numpy as np`  
`import matplotlib.pyplot as plt`  
`from scipy.integrate import solve_ivp`  
`from scipy.optimize import root_scalar`

`class KerrSpacetime:`  
    `def __init__(self, a=0.9):`  
        `self.M = 1.0`  
        `self.a = a`  
        `self.r_plus = 1.0 + np.sqrt(1.0 - a**2)`  
        `self.r_minus = 1.0 - np.sqrt(1.0 - a**2)`  
        `self.Omega_H = a / (2.0 * self.M * self.r_plus)`

    `def delta(self, r):`  
        `return r**2 - 2.0 * self.M * r + self.a**2`

    `def r_star(self, r):`  
        `rp, rm = self.r_plus, self.r_minus`  
        `term_p = (2.0 * rp / (rp - rm)) * np.log(np.abs(r - rp) / 2.0)`  
        `term_m = (2.0 * rm / (rp - rm)) * np.log(np.abs(r - rm) / 2.0)`  
        `return r + term_p - term_m`

    `def r_from_r_star(self, r_star_val):`  
        `if r_star_val > 10:`  
            `r_guess = r_star_val`  
        `elif r_star_val < -10:`  
            `kappa = (self.r_plus - self.r_minus) / (4.0 * self.r_plus)`  
            `r_guess = self.r_plus + np.exp(kappa * r_star_val)`  
        `else:`  
            `r_guess = self.r_plus + 1.0`  
              
        `sol = root_scalar(`  
            `lambda r: self.r_star(r) - r_star_val,`  
            `bracket=[self.r_plus + 1e-12, max(100.0, abs(r_star_val) + 50.0)],`  
            `method='brentq'`  
        `)`  
        `return sol.root`

`def simulate_ringdown(a=0.7, l=2, m=2):`  
    `kerr = KerrSpacetime(a=a)`  
    `N_x = 1200`  
    `r_star_grid = np.linspace(-80.0, 160.0, N_x)`  
    `dx = r_star_grid[1] - r_star_grid[0]`  
    `dt = 0.4 * dx`  
      
    `r_grid = np.array([kerr.r_from_r_star(rs) for rs in r_star_grid])`  
    `delta_grid = kerr.delta(r_grid)`  
    `r2_a2 = r_grid**2 + a**2`  
      
    `V_eff = (delta_grid / (r2_a2**2)) * (`  
        `l * (l + 1) - 6.0 * kerr.M / r_grid + (a**2 * (m**2 - l*(l+1))) / r2_a2`  
    `)`  
    `omega_drag = (2.0 * kerr.M * a * r_grid) / (r2_a2**2)`

    `r0, sigma = 25.0, 3.0`  
    `psi_prev = np.exp(-0.5 * ((r_star_grid - r0) / sigma)**2)`  
    `dpsi_dx = np.gradient(psi_prev, dx)`  
    `psi_curr = psi_prev + dt * dpsi_dx`

    `obs_idx = np.argmin(np.abs(r_star_grid - 60.0))`  
    `n_steps = 2500`  
    `time_arr = np.arange(n_steps) * dt`  
    `waveform = np.zeros(n_steps, dtype=np.complex128)`

    `psi_curr = psi_curr.astype(np.complex128)`  
    `psi_prev = psi_prev.astype(np.complex128)`

    `for n in range(n_steps):`  
        `waveform[n] = psi_curr[obs_idx]`  
        `laplacian = (np.roll(psi_curr, -1) - 2.0 * psi_curr + np.roll(psi_curr, 1)) / (dx**2)`  
        `coeff_drag = 1j * m * omega_drag * dt`  
          
        `psi_next = (`  
            `2.0 * psi_curr - (1.0 - coeff_drag) * psi_prev`   
            `+ (dt**2) * (laplacian - V_eff * psi_curr)`  
        `) / (1.0 + coeff_drag)`  
          
        `psi_next[0] = psi_curr[1] + (dx - dt)/(dx + dt) * (psi_next[1] - psi_curr[0])`  
        `psi_next[-1] = psi_curr[-2] + (dx - dt)/(dx + dt) * (psi_next[-2] - psi_curr[-1])`  
        `psi_prev, psi_curr = psi_curr, psi_next`

    `return time_arr, np.real(waveform)`

`def compute_superradiance_spectrum(a=0.99, l=2, m=2):`  
    `kerr = KerrSpacetime(a=a)`  
    `omega_c = m * kerr.Omega_H`  
    `omegas = np.linspace(0.05, 1.3 * omega_c, 60)`  
    `amplification = []`  
    `rs_min, rs_max = -40.0, 120.0`

    `for w in omegas:`  
        `k_H = w - m * kerr.Omega_H`  
          
        `def sn_ode(rs, y):`  
            `r = kerr.r_from_r_star(rs)`  
            `delta = kerr.delta(r)`  
            `r2_a2 = r**2 + a**2`  
            `lam = l * (l + 1) - 2.0 - 2.0 * a * w * m * (4.0 / (l * (l + 1)))`  
            `K = r2_a2 * w - m * a`  
            `V_pot = (delta / (r2_a2**2)) * (lam + 2.0 - 6.0 * kerr.M / r)`  
            `return [y[1], -( (K / r2_a2)**2 - V_pot ) * y[0]]`

        `y0 = [np.exp(-1j * k_H * rs_min), -1j * k_H * np.exp(-1j * k_H * rs_min)]`  
        `sol = solve_ivp(sn_ode, [rs_min, rs_max], y0, t_eval=[rs_max], rtol=1e-7, atol=1e-9)`  
        `X_end, dX_end = sol.y[0, -1], sol.y[1, -1]`  
          
        `exp_minus = np.exp(-1j * w * rs_max)`  
        `exp_plus = np.exp(+1j * w * rs_max)`  
        `I_amp = 0.5 * (X_end + 1j * dX_end / w) / exp_minus`  
        `R_amp = 0.5 * (X_end - 1j * dX_end / w) / exp_plus`  
          
        `Z = (np.abs(R_amp / I_amp)**2) - 1.0`  
        `amplification.append(Z * 100.0)`

    `return omegas, np.array(amplification), omega_c`

`if __name__ == "__main__":`  
    `t, h_ringdown = simulate_ringdown(a=0.7)`  
    `omegas, Z_pct, omega_c = compute_superradiance_spectrum(a=0.99)`  
    `print(f"Simulation completed. Max superradiance amplification: {np.max(Z_pct):.2f}%")`

### ---

**4.2 物理現象の解釈（QNMリングダウン、超放射、パワー則テール）**

> 1. **初期過渡応答 (Prompt Response)**: パルスが直接観測点を通過するフェーズ。  
> 2. **準固有振動 (Quasinormal Modes: QNM)**: ブラックホール光子球のポアソン障壁に捕獲された波が減衰振動するフェーズ。包絡線の傾き（虚部 $Im(\omega )$）と振動周期（実部 $Re(\omega )$）から、ブラックホールの質量 $M$ とスピン $a$ が決定されます（ブラックホール分光法）。  
> 3. **超放射散乱 (Superradiance)**: 条件 $0<\omega <m{\Omega }_{H}$ を満たす波が、ブラックホールの自転エネルギーを吸収して増幅反射（${Z}_{22}>0$）される現象。

## ---

**5\. $Cl(1,3)$ ワイル場 2+1D 時間発展ソルバ（Python実装）**

時空代数 $Cl(1,3)$ 上で、1階双曲型マクスウェル型ビアンキ恒等式 \$\\mathcal{D} \\land \\mathsf{W} \= 0, \\mathcal{D} \\cdot \\mathsf{W} \= 0\$ に基づき、複素対称トレースレス・ワイルテンソル場 ${W}_{jk}(t,r,\theta )$ を直接時間発展させるソルバクラス：

`class WeylBivectorSolver2D:`  
    `def __init__(self, Nr=180, Nth=64, r_min=1.2, r_max=45.0, a=0.8, m=2):`  
        `self.Nr = Nr`  
        `self.Nth = Nth`  
        `self.m = m`  
        `self.r = np.linspace(r_min, r_max, Nr)`  
        `dth = np.pi / Nth`  
        `self.th = np.linspace(0.5 * dth, np.pi - 0.5 * dth, Nth)`  
        `self.dr, self.dth = self.r[1] - self.r[0], dth`  
        `self.bg = KerrDoranBackground(self.r, self.th, M=1.0, a=a)`  
        `self.W = np.zeros((Nr, Nth, 3, 3), dtype=np.complex128)`

    `def initialize_quadrupole_pulse(self, r0=15.0, sigma=2.5):`  
        `R, TH = self.bg.R, self.bg.TH`  
        `envelope = np.exp(-0.5 * ((R - r0) / sigma)**2) * (np.sin(TH)**2)`  
        `pulse = envelope * np.exp(-1j * 0.4 * (R - r0))`  
        `self.W[..., 1, 1] = pulse`  
        `self.W[..., 2, 2] = -pulse`  
        `self.W[..., 1, 2] = 1j * pulse`  
        `self.W[..., 2, 1] = 1j * pulse`

    `def _diff_r(self, field):`  
        `df = np.zeros_like(field)`  
        `df[2:-2] = (-field[4:] + 8*field[3:-1] - 8*field[1:-3] + field[:-4]) / (12.0 * self.dr)`  
        `df[0] = (-3*field[0] + 4*field[1] - field[2]) / (2.0 * self.dr)`  
        `df[1] = (field[2] - field[0]) / (2.0 * self.dr)`  
        `df[-2] = (field[-1] - field[-3]) / (2.0 * self.dr)`  
        `df[-1] = (3*field[-1] - 4*field[-2] + field[-3]) / (2.0 * self.dr)`  
        `return df`

    `def _diff_th(self, field):`  
        `df = np.zeros_like(field)`  
        `df[:, 1:-1] = (field[:, 2:] - field[:, :-2]) / (2.0 * self.dth)`  
        `sign = (-1)**self.m`  
        `df[:, 0] = (field[:, 1] - sign * field[:, 0]) / (2.0 * self.dth)`  
        `df[:, -1] = (sign * field[:, -1] - field[:, -2]) / (2.0 * self.dth)`  
        `return df`

    `def rhs(self, W):`  
        `bg = self.bg`  
        `dW_dr = self._diff_r(W)`  
        `dW_dth = self._diff_th(W)`  
        `dW_dph = 1j * self.m * W`  
          
        `grad_W = np.zeros((self.Nr, self.Nth, 3, 3, 3), dtype=np.complex128)`  
        `grad_W[..., 0, :, :] = bg.inv_hr[..., None, None] * dW_dr`  
        `grad_W[..., 1, :, :] = bg.inv_hth[..., None, None] * dW_dth`  
        `grad_W[..., 2, :, :] = bg.inv_hph[..., None, None] * dW_dph`  
          
        `curl_W = np.zeros_like(W)`  
        `eps = [(0, 1, 2, 1.0), (1, 2, 0, 1.0), (2, 0, 1, 1.0),`  
               `(0, 2, 1, -1.0), (2, 1, 0, -1.0), (1, 0, 2, -1.0)]`  
        `for a, b, c, sgn in eps:`  
            `curl_W[..., a, :] += 0.5 * sgn * grad_W[..., b, c, :]`  
            `curl_W[..., :, a] += 0.5 * sgn * grad_W[..., b, :, c]`  
              
        `geom_term = np.zeros_like(W)`  
        `r_inv = bg.R_over_rho2`  
        `cot_inv = bg.cot_th * bg.inv_hth`  
        `geom_term[..., 1, 1] = -r_inv * W[..., 1, 1] - cot_inv * W[..., 1, 2]`  
        `geom_term[..., 2, 2] = -r_inv * W[..., 2, 2] + cot_inv * W[..., 1, 2]`  
        `geom_term[..., 1, 2] = -r_inv * W[..., 1, 2] + 0.5 * cot_inv * (W[..., 1, 1] - W[..., 2, 2])`  
        `geom_term[..., 2, 1] = geom_term[..., 1, 2]`  
          
        `Omega_r = bg.Omega_0[..., 0]`  
        `spin_coupling = np.zeros_like(W)`  
        `spin_coupling[..., 1, 1] = -2.0 * Omega_r * W[..., 1, 1]`  
        `spin_coupling[..., 2, 2] = -2.0 * Omega_r * W[..., 2, 2]`  
        `spin_coupling[..., 1, 2] = -2.0 * Omega_r * W[..., 1, 2]`  
        `spin_coupling[..., 2, 1] = spin_coupling[..., 1, 2]`  
          
        `advection = -bg.beta_r[..., None, None] * dW_dr`  
        `dW_dt = advection + 1j * (curl_W + geom_term) + spin_coupling`  
          
        `trace = (dW_dt[..., 0, 0] + dW_dt[..., 1, 1] + dW_dt[..., 2, 2]) / 3.0`  
        `for k in range(3):`  
            `dW_dt[..., k, k] -= trace`  
        `return dW_dt`

## ---

**⚖️ License**

This documentation is provided under the MIT License.  
Copyright © 2026 Gravitational Wave Physics & Spacetime Algebra Working Group. \`\`\`
