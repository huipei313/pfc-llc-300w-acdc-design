"""300W 市电 AC-DC 参数化计算器：85-265VAC -> Boost PFC 390V -> 半桥 LLC -> 48V/6.25A 或 24V/12.5A。

用法：
    python pfc_llc_300w_calc.py             按 VO_SELECT 计算、自检；有 matplotlib 时保存 llc_fha_gain.png
    python pfc_llc_300w_calc.py --vo 24     临时切到 24V/12.5A
    python pfc_llc_300w_calc.py --no-plot   不画图

单位：代码内部全部为 SI；仅磁芯表用 mm、mm2、mm3。任何自检不通过时退出码为 1。
器件与磁芯参数是选型用代表值，定型后按数据手册替换。
"""
import argparse
import math
import os
import sys

# ============================== 1. 规格 ==============================
VO_SELECT = 48              # 一键切换：48 -> 48V/6.25A，24 -> 24V/12.5A
OUTPUTS = {
    24: dict(vo=24.0, io=12.5, ns=4, sr_v=100.0, sr_rds=3.0e-3, sr_qg=80e-9),
    48: dict(vo=48.0, io=6.25, ns=8, sr_v=150.0, sr_rds=9.0e-3, sr_qg=50e-9),
}
VAC_MIN, VAC_MAX = 85.0, 265.0
FLINE_MIN, FLINE_LEAK = 47.0, 60.0      # 母线电容按最低频率，漏电流按最高频率
VBUS = 390.0
VBUS_LLC_MIN, VBUS_LLC_MAX = 340.0, 420.0   # 掉电保持终点 / 过压上限；稳态范围 360-410V
P_BUS_EXTRA = 0.0           # W，母线上 LLC 以外的负载；只影响 PFC 级
T_HOLD = 20e-3
VBUS_RIPPLE_PP = 0.025 * VBUS
ETA_PFC, ETA_LLC, PF = 0.94, 0.95, 0.99
T_AMB, TJ_LIMIT = 50.0, 110.0
VDS_DERATE = 0.80

# ============================== 2. PFC 设计选择 ==============================
FSW_PFC = 65e3              # 二次谐波 130 kHz 仍低于 150 kHz 传导起测点
K_RIPPLE = 0.30             # 低压线峰值处 dI(pp) / 线电流峰值
L_PFC = 800e-6              # 满载偏置下的电感量，不是零偏置标称值
PFC_OCP = 1.30
BRIDGE = dict(name="GBU8K 级 8A/800V", vf=0.95, vrrm=800.0, io=8.0)
PFC_MOS = dict(name="650V/99mΩ 级 SJ", bv=650.0, rds25=0.099, k_hot=1.9, t_sw=25e-9, eoss=8e-6)
SIC = dict(name="650V/8A SiC SBD", bv=650.0, vf=1.5, io=8.0)
V_SPIKE = 50.0
C_BULK, N_BULK = 330e-6, 2
BULK = dict(v=450.0, tol=0.20, irip_120=1.5, k_hf=1.4, derate=0.80)
R_BLEED = 100e3
R_NTC = 5.0

# ============================== 3. LLC 设计选择 ==============================
FR = 100e3
K_SEL, Q_SEL = 5.0, 0.35    # k = Lm/Lr；Q = sqrt(Lr/Cr)/Rac，满载
NP = 33
V_DROP = 0.10               # 副边同步整流 + 绕组压降
OVERLOAD = 1.10
GAIN_MARGIN = 1.10          # 过载时，感性区边界增益 / 所需增益
T_DEAD = 350e-9
ZVS_MARGIN = 1.20
LLC_MOS = dict(name="650V/190mΩ 级 SJ", bv=650.0, rds25=0.19, k_hot=1.9, coss_tr=350e-12, t_off=15e-9)
C_STRAY = 100e-12           # 变压器原边绕组 + 走线 + 散热片
OCP = 1.28                  # 谐振电流峰值限流 / 最大正常峰值；上限由 fs_min 变容性的负载决定
I_SHORT = 13.5              # 输出硬短路时谐振电流峰值：llc_l6699_sim.c 扫相位、母线、CTR，最高 13.4 A
# L6699 定频元件：CF 按手册表 6 配启动频率；STBY 接光耦集电极，低于 1.26 V 进 burst
CF, RF_MIN, RF_MAX, R_SS, C_SS = 220e-12, 21.5e3, 8.66e3, 10e3, 0.47e-6
V_RF, V_STBY = 2.0, 1.26
CR_CAP = dict(v=1000.0, irms=2.0, dvdt=300e6)   # 单只薄膜电容 MKP/FKP，须按手册交流降额曲线核对
C_E12 = [10, 12, 15, 18, 22, 27, 33, 39, 47, 56, 68, 82]
VO_RIPPLE_PP = 0.01

# ============================== 4. 磁芯（PC95 类材料，以厂商手册为准） ==============================
# ae/amin mm2, le mm, ve mm3；aw = 骨架绕线面积 mm2, mlt = 平均匝长 mm，后两项为估计值
CORES = {
    "PQ3220": dict(ae=170.0, amin=142.0, le=55.5, ve=9420.0, aw=47.0, mlt=67.0),
    "PQ3230": dict(ae=167.0, amin=142.0, le=74.6, ve=12500.0, aw=99.0, mlt=67.0),
    "PQ2620": dict(ae=121.0, amin=109.0, le=45.0, ve=5470.0, aw=31.1, mlt=56.4),
}
CORE_XFMR, CORE_LR = "PQ3230", "PQ2620"
B_SAT_100C = 0.39
B_LIM_XFMR = 0.65 * B_SAT_100C      # 工作在 fs_min 时的上限，留启动/偏磁余量
B_LIM_LR = 0.80 * B_SAT_100C        # 限流点
B_LIM_LR_SHORT = 0.95 * B_SAT_100C  # 输出短路瞬间；手册 410 mT，这里已按 390 mT 取
B_AC_LR = 0.10                      # 谐振电感满载交流磁密目标，由磁芯损耗决定
PV_REF, PV_ALPHA, PV_BETA = 300e3, 1.4, 2.5     # W/m3 @100kHz/200mT/100C
J_CU = 5.0e6
KU_MAX = 0.35
K_AC = 1.4                  # 利兹线交流电阻系数
DT_MAX = 50.0

# ============================== 5. EMI 滤波器 ==============================
CIN_FILM = 0.47e-6          # 整流桥后高频薄膜电容
CX_CONV, CX_LINE = 0.47e-6, 0.47e-6
CY_LINE = 4.7e-9            # L-PE、N-PE 各一只 Y2
CY_PS = 2.2e-9              # 原副边跨接 Y1，副边接 PE
CY_PS_CLASS2 = 1.5e-9       # 若改 II 类（无 PE）：只剩跨接 Y1
Y_TOL, X_TOL = 0.20, 0.20
I_LEAK_CLASS1, I_LEAK_CLASS2 = 3.5e-3, 0.25e-3
R_XDIS = 940e3              # 2 x 470k 串联
L_CM, L_DM = 10e-3, 220e-6  # 选定值；L_DM 含共模电感漏感
C_PAR_CM = 15e-12           # 热地散热片方案下，开关节点对 PE 的剩余寄生电容
EMI_MARGIN_DB = 6.0

MU0 = 4e-7 * math.pi
HERE = os.path.dirname(os.path.abspath(__file__))


# ============================== PFC ==============================
def pfc_line_cycle(vac, p_in, l, pts=4000):
    """半个工频周期内逐点积分（CCM 平均电流模式），返回各支路电流应力。"""
    vpk, ipk = math.sqrt(2) * vac, math.sqrt(2) * p_in / vac / PF
    acc = dict(il2=0.0, iq2=0.0, id2=0.0, iavg=0.0, idavg=0.0)
    il_pk = di_max = 0.0
    for j in range(pts):
        s = math.sin(math.pi * (j + 0.5) / pts)
        v, i = vpk * s, ipk * s
        d = 1 - v / VBUS
        di = v * d / (l * FSW_PFC)
        i2 = i * i + di * di / 12
        acc["il2"] += i2
        acc["iq2"] += d * i2
        acc["id2"] += (1 - d) * i2
        acc["iavg"] += i
        acc["idavg"] += (1 - d) * i
        il_pk, di_max = max(il_pk, i + di / 2), max(di_max, di)
    acc = {key: val / pts for key, val in acc.items()}
    return dict(vac=vac, vpk=vpk, iac=ipk / math.sqrt(2), ipk=ipk, il_pk=il_pk, di_max=di_max,
                il_rms=math.sqrt(acc["il2"]), iq_rms=math.sqrt(acc["iq2"]), id_rms=math.sqrt(acc["id2"]),
                iavg=acc["iavg"], idavg=acc["idavg"])


def design_pfc(p_llc_in, i_llc_hf):
    p_bus = p_llc_in + P_BUS_EXTRA
    p_in = p_bus / ETA_PFC
    lo, hi = pfc_line_cycle(VAC_MIN, p_in, L_PFC), pfc_line_cycle(VAC_MAX, p_in, L_PFC)
    r = dict(p_bus=p_bus, p_in=p_in, lo=lo, hi=hi)
    r["d_pk"] = 1 - lo["vpk"] / VBUS
    r["l_req"] = lo["vpk"] * r["d_pk"] / (FSW_PFC * K_RIPPLE * lo["ipk"])
    r["di_worst"] = VBUS / (4 * L_PFC * FSW_PFC)
    r["i_ocp"] = PFC_OCP * lo["il_pk"]
    r["li2"] = L_PFC * r["i_ocp"] ** 2
    r["p_bridge"] = 2 * BRIDGE["vf"] * lo["iavg"]
    r["p_mos"] = dict(cond=lo["iq_rms"] ** 2 * PFC_MOS["rds25"] * PFC_MOS["k_hot"],
                      sw=VBUS * lo["iavg"] * PFC_MOS["t_sw"] * FSW_PFC, oss=PFC_MOS["eoss"] * FSW_PFC)
    r["p_mos_sum"] = sum(r["p_mos"].values())
    r["rth_ja"] = (TJ_LIMIT - T_AMB) / r["p_mos_sum"]
    r["p_sic"] = SIC["vf"] * lo["idavg"]

    # 母线电容：纹波与保持时间都按 -20% 容差核算
    w = 2 * math.pi * FLINE_MIN
    c_min = r["c_min"] = N_BULK * C_BULK * (1 - BULK["tol"])
    r["dv_bus"] = p_bus / (w * c_min * VBUS)
    r["c_ripple"] = p_bus / (w * VBUS * VBUS_RIPPLE_PP)
    v1 = VBUS - r["dv_bus"] / 2
    r["c_hold"] = 2 * p_bus * T_HOLD / (v1 ** 2 - VBUS_LLC_MIN ** 2)
    r["t_hold"] = c_min * (v1 ** 2 - VBUS_LLC_MIN ** 2) / (2 * p_bus)
    r["i_lf"] = p_bus / VBUS / math.sqrt(2)
    r["i_hf_pfc"] = math.sqrt(lo["id_rms"] ** 2 - lo["idavg"] ** 2 - r["i_lf"] ** 2)
    r["i_hf"] = math.hypot(r["i_hf_pfc"], i_llc_hf)
    r["i_cap_eq"] = math.hypot(r["i_lf"], r["i_hf"] / BULK["k_hf"]) / N_BULK
    c_max = N_BULK * C_BULK * (1 + BULK["tol"])
    r["t_bleed"] = R_BLEED * c_max * math.log(VBUS_LLC_MAX / 60)
    r["e_bus"] = 0.5 * N_BULK * C_BULK * VBUS ** 2
    r["losses"] = {"整流桥": r["p_bridge"], "PFC MOSFET": r["p_mos_sum"], "SiC 二极管": r["p_sic"],
                   "PFC 电感(预算)": 0.008 * p_bus, "EMI/NTC/泄放(预算)": 2.5}
    r["eta"] = p_bus / (p_bus + sum(r["losses"].values()))
    return r


# ============================== LLC：FHA ==============================
def gain(fn, k, q):
    return 1 / math.hypot(1 + (1 - 1 / fn ** 2) / k, q * (fn - 1 / fn))


def zin(fn, k, q):
    """归一化到 Z0 的谐振腔输入阻抗；虚部 > 0 即感性。"""
    zm = 1j * k * fn
    return 1j * (fn - 1 / fn) + (zm if q == 0 else zm / (1 + zm * q))


def inductive_edge(k, q):
    """容性/感性边界频率（归一化），位于 fm 与 fr 之间。"""
    lo, hi = 1 / math.sqrt(k + 1), 1.0
    for _ in range(80):
        mid = (lo + hi) / 2
        lo, hi = (lo, mid) if zin(mid, k, q).imag > 0 else (mid, hi)
    return hi


def solve_fn(m, k, q, fn_max=4.0):
    """在感性区内求给出增益 m 的频率；边界增益不足或频率超范围返回 None。"""
    lo, hi = inductive_edge(k, q), fn_max
    if gain(lo * 1.0001, k, q) < m or gain(hi, k, q) > m:
        return None
    for _ in range(80):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if gain(mid, k, q) > m else (lo, mid)
    return (lo + hi) / 2


def pick_cr(c_ideal):
    """两只同值 E12 薄膜电容并联。"""
    each = min((s * 10.0 ** e for e in (-10, -9, -8) for s in C_E12), key=lambda c: abs(math.log(2 * c / c_ideal)))
    return each, 2 * each


def tank(vo_eff, n, rac, k, q, snap=True):
    cr = 1 / (2 * math.pi * FR * q * rac)
    each = cr / 2
    if snap:
        each, cr = pick_cr(cr)
    lr = 1 / ((2 * math.pi * FR) ** 2 * cr)
    if snap:
        lr = round(lr * 1e6) * 1e-6
    lm = k * lr
    if snap:
        lm = round(lm / 5e-6) * 5e-6
    return dict(cr=cr, cr_each=each, lr=lr, lm=lm, k=lm / lr, q=math.sqrt(lr / cr) / rac,
                fr=1 / (2 * math.pi * math.sqrt(lr * cr)),
                fm=1 / (2 * math.pi * math.sqrt((lr + lm) * cr)))


def llc_point(t, n, vo_eff, io, vin, load):
    """load 为相对满载倍数。"""
    m = 2 * n * vo_eff / vin
    q = t["q"] * load
    fn = solve_fn(m, t["k"], q)
    edge = inductive_edge(t["k"], q)
    p = dict(vin=vin, load=load, m=m, q=q, fn=fn, edge=edge, m_edge=gain(edge * 1.0001, t["k"], q))
    if fn is None:
        return p
    fs = p["fs"] = fn * t["fr"]
    # fs<fr 时 Lm 只在半个 Tr 内被钳位，励磁峰值按 fr 计；fs>fr 时按 fs 计
    p["im_pk"] = n * vo_eff / (4 * t["lm"] * max(fs, t["fr"]))
    i_oe = math.pi / (2 * math.sqrt(2)) * io * load / n
    i_m = 2 * math.sqrt(2) / math.pi * n * vo_eff / (2 * math.pi * fs * t["lm"])
    p["ir"] = math.hypot(i_oe, i_m)
    z = zin(fn, t["k"], q)
    p["phase"] = math.degrees(math.atan2(z.imag, z.real))
    p["i_off_fha"] = math.sqrt(2) * p["ir"] * math.sin(math.radians(p["phase"]))
    p["vcr_pk"] = vin / 2 + math.sqrt(2) * p["ir"] / (2 * math.pi * fs * t["cr"])
    p["t_dead_min"] = C_NODE * vin / p["im_pk"]
    return p


C_NODE = 2 * LLC_MOS["coss_tr"] + C_STRAY


# ============================== 磁性元件 ==============================
def core_loss(core, f, b_pk):
    return PV_REF * (f / 100e3) ** PV_ALPHA * (b_pk / 0.2) ** PV_BETA * core["ve"] * 1e-9


def rth_core(core):
    return 53.0 * (core["ve"] / 1000) ** -0.54


def copper(core, ampere_turns_rms):
    """按电流密度 J_CU 配铜：返回 (填充率, 铜损)。"""
    area = ampere_turns_rms / J_CU
    rho = 1.724e-8 * (1 + 0.00393 * 80)
    return area * 1e6 / core["aw"], rho * J_CU ** 2 * area * core["mlt"] * 1e-3 * K_AC


def design_xfmr(name, t, n, ns, vo_eff, io, fs_min, ir):
    core = CORES[name]
    b_max = n * vo_eff / (4 * NP * core["amin"] * 1e-6 * fs_min)
    b_ac = n * vo_eff / (4 * NP * core["ae"] * 1e-6 * t["fr"])
    ku, p_cu = copper(core, NP * ir + 2 * ns * io * math.pi / 4)
    p_core = core_loss(core, t["fr"], b_ac)
    return dict(name=name, b_max=b_max, b_ac=b_ac, ku=ku, p_cu=p_cu, p_core=p_core, p=p_cu + p_core,
                dt=(p_cu + p_core) * rth_core(core), gap=MU0 * NP ** 2 * core["ae"] * 1e-6 / t["lm"])


def design_lr(t, ir_pk, i_ocp, ir_rms):
    core = CORES[CORE_LR]
    turns = max(math.ceil(t["lr"] * ir_pk / (B_AC_LR * core["ae"] * 1e-6)),
                math.ceil(t["lr"] * i_ocp / (B_LIM_LR * core["amin"] * 1e-6)),
                math.ceil(t["lr"] * I_SHORT / (B_LIM_LR_SHORT * core["amin"] * 1e-6)))
    b_ac = t["lr"] * ir_pk / (turns * core["ae"] * 1e-6)
    ku, p_cu = copper(core, turns * ir_rms)
    p_core = core_loss(core, t["fr"], b_ac)
    return dict(n=turns, b_ac=b_ac, b_ocp=t["lr"] * i_ocp / (turns * core["amin"] * 1e-6),
                b_short=t["lr"] * I_SHORT / (turns * core["amin"] * 1e-6), ku=ku,
                p=p_cu + p_core, dt=(p_cu + p_core) * rth_core(core),
                gap=MU0 * turns ** 2 * core["ae"] * 1e-6 / t["lr"])


def l6699_timing(t):
    """返回 最低 / 进入 burst / 光耦饱和 / 启动 频率，以及启动瞬间（输出视为短路）的基波峰值。"""
    f = lambda i: i / (3 * V_RF * CF)
    i0 = V_RF / RF_MIN
    f_ss = f(i0 + V_RF / R_SS)
    w = 2 * math.pi * f_ss
    i_ss = 2 * VBUS / math.pi / (w * t["lr"] - 1 / (w * t["cr"]))
    return f(i0), f(i0 + (V_RF - V_STBY) / RF_MAX), f(i0 + V_RF / RF_MAX), f_ss, i_ss


# ============================== LLC 主设计 ==============================
def design_llc(out):
    vo, io, ns = out["vo"], out["io"], out["ns"]
    vo_eff = vo + V_DROP
    r = dict(out=out, vo=vo, io=io, po=vo * io, ns=ns, vo_eff=vo_eff, n=NP / ns, n_ideal=VBUS / 2 / vo_eff)
    n = r["n"]
    r["p_in"] = r["po"] / ETA_LLC
    rac = r["rac"] = 8 / math.pi ** 2 * n ** 2 * vo_eff / io
    t = r["t"] = tank(vo_eff, n, rac, K_SEL, Q_SEL)

    vins = (VBUS_LLC_MIN, VBUS, VBUS_LLC_MAX)
    r["points"] = pts = [llc_point(t, n, vo_eff, io, v, ld) for v in vins for ld in (OVERLOAD, 1.0, 0.1, 0.0)]
    r["feasible"] = all(p["fn"] for p in pts)
    if not r["feasible"]:
        return r
    r["fs_lo"], r["fs_hi"] = min(p["fs"] for p in pts), max(p["fs"] for p in pts)
    r["fs_min"] = math.floor(r["fs_lo"] * 0.97 / 1e3) * 1e3
    r["fs_max"] = math.ceil(r["fs_hi"] * 1.10 / 5e3) * 5e3
    r["worst_edge"] = next(p for p in pts if p["vin"] == VBUS_LLC_MIN and p["load"] == OVERLOAD)

    # 负载重到多少倍时 fs_min 落入容性区
    lo, hi = OVERLOAD, 50.0
    for _ in range(60):
        mid = (lo + hi) / 2
        lo, hi = (lo, mid) if inductive_edge(t["k"], t["q"] * mid) * t["fr"] > r["fs_min"] else (mid, hi)
    r["load_cap"] = lo

    r["t_dead_min"] = max(p["t_dead_min"] for p in pts)
    r["im_min"] = min(p["im_pk"] for p in pts)
    r["lm_max"] = t["lm"] * T_DEAD / (ZVS_MARGIN * r["t_dead_min"])
    r["e_l"] = 0.5 * (t["lm"] + t["lr"]) * r["im_min"] ** 2
    r["e_c"] = 0.5 * C_NODE * VBUS_LLC_MAX ** 2

    full = [p for p in pts if p["load"] >= 1.0]
    r["nom"] = nom = next(p for p in pts if p["vin"] == VBUS and p["load"] == 1.0)
    r["ir_max"] = max(p["ir"] for p in full)
    r["i_ocp"] = OCP * math.sqrt(2) * r["ir_max"]
    im_low = math.sqrt(2) / math.pi ** 2 * n * vo_eff / (r["fs_min"] * t["lm"])
    r["load_ocp"] = math.sqrt(r["i_ocp"] ** 2 / 2 - im_low ** 2) * n * 2 * math.sqrt(2) / (math.pi * io)
    r["vcr_pk"] = max(p["vcr_pk"] for p in full)
    r["vcr_ac"] = max(p["ir"] / (2 * math.pi * p["fs"] * t["cr"]) for p in full)
    r["vcr_ocp"] = VBUS_LLC_MIN / 2 + r["i_ocp"] / (2 * math.pi * r["fs_min"] * t["cr"])
    r["dvdt"] = r["i_ocp"] / t["cr"]

    r["xfmrs"] = {name: design_xfmr(name, t, n, ns, vo_eff, io, r["fs_min"], nom["ir"]) for name in ("PQ3220", "PQ3230")}
    r["xfmr"] = r["xfmrs"][CORE_XFMR]
    r["lrm"] = design_lr(t, math.sqrt(2) * nom["ir"], r["i_ocp"], nom["ir"])

    r["isr_rms"], r["isr_pk"] = io * math.pi / 4, io * math.pi / 2
    r["vsr"] = 2 * vo_eff * VBUS_LLC_MAX / VBUS
    r["ico"] = io * math.sqrt(math.pi ** 2 / 8 - 1)
    r["esr_req"] = VO_RIPPLE_PP * vo / r["isr_pk"]
    r["i_bus_hf"] = math.sqrt(max(0.0, nom["ir"] ** 2 / 2 - (r["p_in"] / VBUS) ** 2))
    r["losses"] = {
        "半桥 MOSFET 导通": nom["ir"] ** 2 * LLC_MOS["rds25"] * LLC_MOS["k_hot"],
        "半桥 MOSFET 关断": VBUS * nom["im_pk"] * LLC_MOS["t_off"] * nom["fs"],
        "同步整流": 2 * r["isr_rms"] ** 2 * out["sr_rds"] * 1.5 + 2 * out["sr_qg"] * 12 * nom["fs"],
        "主变": r["xfmr"]["p"], "谐振电感": r["lrm"]["p"],
        "Cr/Cout/控制(预算)": 3.0,
    }
    r["eta"] = r["po"] / (r["po"] + sum(r["losses"].values()))
    return r


def sweep_kq(r):
    """k/Q 选取表：理想（未取标称值）谐振腔。"""
    rows = []
    for k in (4.0, 5.0, 6.0, 7.0, 8.0):
        for q in (0.30, 0.35, 0.40, 0.45):
            t = tank(r["vo_eff"], r["n"], r["rac"], k, q, snap=False)
            a = llc_point(t, r["n"], r["vo_eff"], r["io"], VBUS_LLC_MIN, OVERLOAD)
            b = llc_point(t, r["n"], r["vo_eff"], r["io"], VBUS_LLC_MAX, 0.0)
            margin = a["m_edge"] / a["m"]
            ok = a["fn"] and b["fn"] and margin >= GAIN_MARGIN and b["t_dead_min"] * ZVS_MARGIN <= T_DEAD
            im = r["n"] * r["vo_eff"] / (4 * t["lm"] * FR)
            rows.append((k, q, t, a, b, margin, im, ok))
    return rows


# ============================== EMI ==============================
def cispr_b(f):
    """EN 55032 Class B 传导，150-500 kHz：返回 (QP, AV) dBuV。"""
    x = math.log10(f / 150e3) / math.log10(500 / 150)
    return 66 - 10 * x, 56 - 10 * x


def dbuv(v):
    return 20 * math.log10(v / 1e-6)


def design_emi(p_in):
    r = dict()
    h = r["h"] = math.ceil(150e3 / FSW_PFC)
    f = r["f"] = h * FSW_PFC
    w = 2 * math.pi * f
    target = r["target"] = cispr_b(f)[1] - EMI_MARGIN_DB

    # 差模：电感纹波三角波的 h 次谐波，占空比取最不利
    i_dm = r["i_dm"] = VBUS / (L_PFC * FSW_PFC * (math.pi * h) ** 2) / math.sqrt(2)
    r["v_dm0"] = dbuv(i_dm * 50)
    r["att_dm"] = r["v_dm0"] - target
    z_line = 1 / (1 / 100 + 1j * w * CX_LINE)
    r["att_dm_cx"] = 20 * math.log10(100 / abs(z_line))
    c_conv = r["c_conv"] = CX_CONV + CIN_FILM
    r["f_dm"] = f / 10 ** ((r["att_dm"] - r["att_dm_cx"]) / 40)
    r["l_dm"] = 1 / ((2 * math.pi * r["f_dm"]) ** 2 * c_conv)
    zc = 1 / (1j * w * c_conv)
    r["v_dm"] = dbuv(abs(i_dm * zc / (zc + 1j * w * L_DM + z_line) * z_line) / 2)

    # 共模：开关节点方波经寄生电容注入 PE，LISN 共模阻抗 25 ohm
    i_cm = r["i_cm"] = 2 * VBUS / (math.pi * h) / math.sqrt(2) * w * C_PAR_CM
    cy = 2 * CY_LINE
    r["v_cm0"] = dbuv(i_cm * 25)
    r["att_cm"] = r["v_cm0"] - target
    r["f_cm"] = f / 10 ** (r["att_cm"] / 40)
    r["l_cm"] = 1 / ((2 * math.pi * r["f_cm"]) ** 2 * cy)
    zy = 1 / (1j * w * cy)
    r["v_cm"] = dbuv(abs(i_cm * zy / (zy + 1j * w * L_CM + 25)) * 25)

    k = 2 * math.pi * FLINE_LEAK * VAC_MAX * (1 + Y_TOL)
    r["leak1"] = k * (2 * CY_LINE + CY_PS)
    r["leak2"] = k * CY_PS_CLASS2
    r["cy_max1"], r["cy_max2"] = I_LEAK_CLASS1 / k, I_LEAK_CLASS2 / k
    c_x = (CX_CONV + CX_LINE) * (1 + X_TOL)
    r["v_x2s"] = math.sqrt(2) * VAC_MAX * math.exp(-2 / (R_XDIS * c_x))
    r["p_xdis"] = VAC_MAX ** 2 / R_XDIS
    r["pf_x"] = math.cos(math.atan(2 * math.pi * 50 * (CX_CONV + CX_LINE) * 230 ** 2 / p_in))
    return r


# ============================== 自检 ==============================
def self_test():
    """验证公式本身，与当前设计无关。"""
    for k in (3.0, 5.0, 8.0):
        for q in (0.2, 0.5, 1.0):
            assert abs(gain(1.0, k, q) - 1) < 1e-12, "fs=fr 处增益必须为 1 且与负载无关"
            for fn in (0.6, 0.9, 1.4):
                zm = 1j * k * fn / (1 + 1j * k * fn * q)
                assert abs(abs(zm / zin(fn, k, q)) / gain(fn, k, q) - 1) < 1e-9, "增益式与阻抗分压不一致"
            edge = inductive_edge(k, q)
            assert 1 / math.sqrt(k + 1) < edge < 1, "感性边界必须在 fm 与 fr 之间"
            peak = max((gain(0.2 + 0.0005 * i, k, q), 0.2 + 0.0005 * i) for i in range(2400))[1]
            assert edge >= peak - 1e-3, "感性边界必须在增益峰值频率右侧"
        assert abs(inductive_edge(k, 0) - 1 / math.sqrt(k + 1)) < 1e-9, "空载边界应为 fm"
        assert abs(gain(1e4, k, 0) - k / (k + 1)) < 1e-6, "空载高频增益应趋于 k/(k+1)"
    assert gain(0.8, 5, 0.3) > 1 > gain(1.3, 5, 0.3), "fs<fr 升压、fs>fr 降压"
    assert zin(1.3, 5, 0.3).imag > 0, "fs>fr 必为感性"

    p = pfc_line_cycle(100.0, 300.0, 1.0)     # 大电感消去纹波，对照闭式解
    a = p["vpk"] / VBUS
    assert abs(p["iq_rms"] / (p["ipk"] * math.sqrt(0.5 - 4 * a / (3 * math.pi))) - 1) < 1e-3
    assert abs(p["id_rms"] / (p["ipk"] * math.sqrt(4 * a / (3 * math.pi))) - 1) < 1e-3
    assert abs(p["idavg"] - 300.0 / PF / VBUS) < 1e-3, "二极管平均电流应等于母线电流"

    n, vo, lm, f, ae = 8.0, 24.0, 300e-6, 100e3, 160e-6
    im = n * vo / (4 * lm * f)
    assert abs(lm * im / (NP * ae) - n * vo / (4 * NP * ae * f)) < 1e-12, "两种磁密算法必须一致"
    assert abs(cispr_b(150e3)[1] - 56) < 1e-9 and abs(cispr_b(500e3)[1] - 46) < 1e-9


def run_checks(pfc, llc, emi):
    out = []

    def check(name, ok, detail):
        out.append((bool(ok), name, detail))

    lo = pfc["lo"]
    check("PFC 电感满足纹波目标", L_PFC >= pfc["l_req"], f"{L_PFC * 1e6:.0f} >= {pfc['l_req'] * 1e6:.0f} uH")
    check("整流桥电流/耐压", lo["iavg"] <= 0.6 * BRIDGE["io"] and math.sqrt(2) * VAC_MAX * 1.5 <= BRIDGE["vrrm"],
          f"{lo['iavg']:.2f} A <= {0.6 * BRIDGE['io']:.1f} A；{math.sqrt(2) * VAC_MAX * 1.5:.0f} <= {BRIDGE['vrrm']:.0f} V")
    vds = VBUS_LLC_MAX + V_SPIKE
    check("PFC MOS/SiC 电压降额", vds <= VDS_DERATE * PFC_MOS["bv"] and vds <= VDS_DERATE * SIC["bv"],
          f"{vds:.0f} V <= {VDS_DERATE * PFC_MOS['bv']:.0f} V")
    check("PFC MOS 散热可实现", pfc["rth_ja"] >= 8, f"允许 θJA {pfc['rth_ja']:.1f} >= 8 K/W")
    check("SiC 平均电流", lo["idavg"] <= 0.5 * SIC["io"], f"{lo['idavg']:.2f} A <= {0.5 * SIC['io']:.1f} A")
    check("母线工频纹波", pfc["dv_bus"] <= VBUS_RIPPLE_PP, f"{pfc['dv_bus']:.1f} <= {VBUS_RIPPLE_PP:.1f} Vpp（C -20%）")
    check("保持时间", pfc["t_hold"] >= T_HOLD, f"{pfc['t_hold'] * 1e3:.1f} >= {T_HOLD * 1e3:.0f} ms（C -20%，从纹波谷底起）")
    check("电容纹波电流", pfc["i_cap_eq"] <= BULK["derate"] * BULK["irip_120"],
          f"{pfc['i_cap_eq']:.2f} <= {BULK['derate'] * BULK['irip_120']:.2f} A/只（折算 120 Hz）")
    v_cap = VBUS_LLC_MAX + pfc["dv_bus"] / 2
    check("电容耐压", v_cap <= 0.95 * BULK["v"], f"{v_cap:.0f} V <= {0.95 * BULK['v']:.0f} V")
    check("PFC 效率假设偏保守", pfc["eta"] >= ETA_PFC, f"估算 {pfc['eta'] * 100:.1f}% >= {ETA_PFC * 100:.0f}%（85VAC）")

    check("匝比偏差", abs(llc["n"] / llc["n_ideal"] - 1) <= 0.02, f"{llc['n']:.3f} 对理想 {llc['n_ideal']:.3f}")
    check("LLC 全工况可调压且均在感性区", llc["feasible"], f"{VBUS_LLC_MIN:.0f}/{VBUS:.0f}/{VBUS_LLC_MAX:.0f} V x 0/10/100/110% 负载")
    if llc["feasible"]:
        t, e = llc["t"], llc["worst_edge"]
        check("过载增益裕量", e["m_edge"] >= GAIN_MARGIN * e["m"],
              f"感性边界增益 {e['m_edge']:.3f} >= {GAIN_MARGIN} x {e['m']:.3f}")
        check("fs_min 在过载感性区内", llc["fs_min"] >= 1.03 * e["edge"] * t["fr"],
              f"{llc['fs_min'] / 1e3:.0f} >= 1.03 x {e['edge'] * t['fr'] / 1e3:.1f} kHz")
        check("限流先于容性区动作", 1.05 * llc["load_ocp"] <= llc["load_cap"],
              f"fs_min 处限流对应 {llc['load_ocp'] * 100:.0f}% 负载，x1.05 <= {llc['load_cap'] * 100:.0f}%")
        check("空载高频端可降压", t["k"] / (t["k"] + 1) < 2 * llc["n"] * llc["vo_eff"] / VBUS_LLC_MAX,
              f"k/(k+1)={t['k'] / (t['k'] + 1):.3f} < {2 * llc['n'] * llc['vo_eff'] / VBUS_LLC_MAX:.3f}")
        check("死区足够抽干结电容电荷", ZVS_MARGIN * llc["t_dead_min"] <= T_DEAD,
              f"{ZVS_MARGIN} x {llc['t_dead_min'] * 1e9:.0f} <= {T_DEAD * 1e9:.0f} ns")
        check("ZVS 能量条件", llc["e_l"] >= 2 * llc["e_c"], f"{llc['e_l'] * 1e6:.0f} uJ >= 2 x {llc['e_c'] * 1e6:.0f} uJ")
        need = C_NODE * VBUS_LLC_MIN / T_DEAD
        check("重载关断电流仍为正", e["i_off_fha"] >= need, f"FHA {e['i_off_fha']:.2f} A >= {need:.2f} A（相角 {e['phase']:.0f}°）")
        check("死区占比", T_DEAD * llc["fs_hi"] <= 0.06, f"{T_DEAD * llc['fs_hi'] * 100:.1f}% <= 6% 周期")
        check("Cr 耐压（限流点）", llc["vcr_ocp"] <= 0.7 * CR_CAP["v"], f"{llc['vcr_ocp']:.0f} V <= {0.7 * CR_CAP['v']:.0f} V")
        check("Cr 单只电流 / dv/dt", llc["ir_max"] / 2 <= 0.8 * CR_CAP["irms"] and llc["dvdt"] <= CR_CAP["dvdt"],
              f"{llc['ir_max'] / 2:.2f} <= {0.8 * CR_CAP['irms']:.1f} A；{llc['dvdt'] / 1e6:.0f} <= {CR_CAP['dvdt'] / 1e6:.0f} V/us")
        x, l = llc["xfmr"], llc["lrm"]
        check("主变 B_max（fs_min，按 Amin）", x["b_max"] <= B_LIM_XFMR, f"{x['b_max'] * 1e3:.0f} <= {B_LIM_XFMR * 1e3:.0f} mT")
        check("主变窗口与温升", x["ku"] <= KU_MAX and x["dt"] <= DT_MAX, f"Ku {x['ku']:.2f} <= {KU_MAX}；{x['dt']:.0f} <= {DT_MAX:.0f} K")
        check("谐振电感 B_max（限流点）", l["b_ocp"] <= B_LIM_LR, f"{l['b_ocp'] * 1e3:.0f} <= {B_LIM_LR * 1e3:.0f} mT")
        check("谐振电感 B_max（输出短路）", l["b_short"] <= B_LIM_LR_SHORT,
              f"{l['b_short'] * 1e3:.0f} <= {B_LIM_LR_SHORT * 1e3:.0f} mT，按 {I_SHORT:.1f} A")
        check("谐振电感窗口与温升", l["ku"] <= KU_MAX and l["dt"] <= DT_MAX, f"Ku {l['ku']:.2f} <= {KU_MAX}；{l['dt']:.0f} <= {DT_MAX:.0f} K")
        f_lo, f_burst, f_sat, f_ss, i_ss = l6699_timing(t)
        check("L6699 最低频率在感性区且够低", 1.03 * e["edge"] * t["fr"] <= f_lo <= e["fs"],
              f"{f_lo / 1e3:.1f} kHz，过载需要 {e['fs'] / 1e3:.1f} kHz")
        check("正常工作不误入 burst", f_burst >= 1.10 * llc["fs_hi"], f"{f_burst / 1e3:.0f} >= 1.1 x {llc['fs_hi'] / 1e3:.0f} kHz")
        check("L6699 频率不超过 300 kHz", max(f_sat, f_ss) <= 300e3, f"饱和 {f_sat / 1e3:.0f}，启动 {f_ss / 1e3:.0f} kHz")
        check("启动首段低于一级限流", i_ss < llc["i_ocp"], f"基波估算 {i_ss:.1f} < {llc['i_ocp']:.1f} A")
        check("同步整流耐压含振铃", 1.3 * llc["vsr"] <= 0.9 * llc["out"]["sr_v"],
              f"1.3 x {llc['vsr']:.0f} V <= {0.9 * llc['out']['sr_v']:.0f} V")
        check("LLC 效率假设偏保守", llc["eta"] >= ETA_LLC, f"估算 {llc['eta'] * 100:.1f}% >= {ETA_LLC * 100:.0f}%")

    check("I 类漏电流", emi["leak1"] <= I_LEAK_CLASS1, f"{emi['leak1'] * 1e3:.2f} <= {I_LEAK_CLASS1 * 1e3} mA（265V/60Hz，Cy +20%）")
    check("II 类方案漏电流", emi["leak2"] <= I_LEAK_CLASS2, f"{emi['leak2'] * 1e3:.3f} <= {I_LEAK_CLASS2 * 1e3} mA")
    check("X2 断电 2 s 放电", emi["v_x2s"] <= 60, f"{emi['v_x2s']:.0f} V <= 60 V")
    check("差模电感满足估算", emi["v_dm"] <= emi["target"], f"{emi['v_dm']:.1f} <= {emi['target']:.1f} dBuV")
    check("共模电感满足估算", emi["v_cm"] <= emi["target"], f"{emi['v_cm']:.1f} <= {emi['target']:.1f} dBuV")
    return out


# ============================== 输出 ==============================
def head(k, title):
    print(f"\n[{k}] {title}\n" + "-" * 78)


def row(name, value, note=""):
    pad = 30 - sum(2 if ord(c) > 0x2E80 else 1 for c in name)
    print(f"  {name}{' ' * max(1, pad)}{value}" + (f"   {note}" if note else ""))


def report(pfc, llc, emi):
    lo, hi = pfc["lo"], pfc["hi"]
    print("=" * 78)
    print(f"300W PFC + LLC  {VAC_MIN:.0f}-{VAC_MAX:.0f}VAC -> {VBUS:.0f}V -> {llc['vo']:.0f}V/{llc['io']}A")
    print("=" * 78)

    head("A1", "PFC 功率级（85VAC 满载为最坏点）")
    row("母线功率 / 交流输入", f"{pfc['p_bus']:.0f} / {pfc['p_in']:.0f} W")
    for o in (lo, hi):
        row(f"{o['vac']:.0f}VAC 输入电流", f"Irms={o['iac']:.2f} A  Ipk={o['ipk']:.2f} A")
    row("整流桥损耗", f"{pfc['p_bridge']:.1f} W", f"2 x {BRIDGE['vf']} V x {lo['iavg']:.2f} A，{BRIDGE['name']}")
    row("电感 需要 / 选用", f"{pfc['l_req'] * 1e6:.0f} / {L_PFC * 1e6:.0f} uH", f"{FSW_PFC / 1e3:.0f} kHz，D(峰值)={pfc['d_pk']:.2f}")
    row("电感电流 峰值 / 有效值", f"{lo['il_pk']:.2f} / {lo['il_rms']:.2f} A", f"85V 峰值处 dI={lo['di_max']:.2f} App")
    row("最大纹波 (Vin=200V)", f"{pfc['di_worst']:.2f} App")
    row("限流点 / 饱和电流要求", f"{pfc['i_ocp']:.1f} A", f"LI^2={pfc['li2'] * 1e3:.0f} mJ")
    row("MOSFET", f"Irms={lo['iq_rms']:.2f} A  Vds={VBUS_LLC_MAX + V_SPIKE:.0f} V", PFC_MOS["name"])
    p = pfc["p_mos"]
    row("  损耗 导通/开关/Coss", f"{p['cond']:.2f} / {p['sw']:.2f} / {p['oss']:.2f} W", f"允许 θJA <= {pfc['rth_ja']:.1f} K/W")
    row("SiC 二极管", f"Iavg={lo['idavg']:.2f} A  Irms={lo['id_rms']:.2f} A  VR={VBUS_LLC_MAX + V_SPIKE:.0f} V", f"{SIC['name']}，{pfc['p_sic']:.1f} W")

    head("A2", f"{VBUS:.0f}V 母线电容")
    row("按纹波 / 按保持时间需要", f"{pfc['c_ripple'] * 1e6:.0f} / {pfc['c_hold'] * 1e6:.0f} uF", "均为容差后的最小有效值")
    row("选用", f"{N_BULK} x {C_BULK * 1e6:.0f} uF/{BULK['v']:.0f} V", f"-20% 后 {pfc['c_min'] * 1e6:.0f} uF")
    row("实得 纹波 / 保持时间", f"{pfc['dv_bus']:.1f} Vpp / {pfc['t_hold'] * 1e3:.1f} ms", f"到 {VBUS_LLC_MIN:.0f} V")
    row("纹波电流 100Hz / 高频", f"{pfc['i_lf']:.2f} / {pfc['i_hf']:.2f} A", f"每只折算 120 Hz {pfc['i_cap_eq']:.2f} A")
    row("储能 / 泄放到 60V", f"{pfc['e_bus']:.0f} J / {pfc['t_bleed']:.0f} s", f"泄放电阻 {R_BLEED / 1e3:.0f} kΩ，{VBUS ** 2 / R_BLEED:.1f} W")
    row("冷态浪涌", f"{math.sqrt(2) * VAC_MAX / R_NTC:.0f} A", f"NTC {R_NTC:.0f} Ω + 继电器旁路")

    t, n = llc["t"], llc["n"]
    head("B1", "LLC 匝比与谐振腔")
    row("匝比 理想 / 实取", f"{llc['n_ideal']:.3f} / {n:.3f}", f"Np:Ns:Ns = {NP}:{llc['ns']}:{llc['ns']}")
    row("Rac", f"{llc['rac']:.1f} Ω", "8n^2/π^2 x RL")
    row("Lr / Lm / Cr", f"{t['lr'] * 1e6:.0f} / {t['lm'] * 1e6:.0f} uH / {t['cr'] * 1e9:.0f} nF", f"Cr = 2 x {t['cr_each'] * 1e9:.0f} nF")
    row("fr / fm", f"{t['fr'] / 1e3:.1f} / {t['fm'] / 1e3:.1f} kHz")
    row("k / Q(满载)", f"{t['k']:.2f} / {t['q']:.3f}")

    print(f"\n  k/Q 选取（{OVERLOAD:.0%} 负载 @{VBUS_LLC_MIN:.0f}V 看增益裕量，空载 @{VBUS_LLC_MAX:.0f}V 看死区；死区设定 {T_DEAD * 1e9:.0f} ns）")
    print(f"  {'k':>4}{'Q':>6}{'Lm uH':>8}{'裕量':>7}{'fs_lo':>8}{'fs_hi':>8}{'Im_pk A':>9}{'td_min':>8}  判定")
    for k, q, tk, a, b, margin, im, ok in sweep_kq(llc):
        f1 = f"{a['fs'] / 1e3:.0f}" if a["fn"] else "-"
        f2, td = (f"{b['fs'] / 1e3:.0f}", f"{b['t_dead_min'] * 1e9:.0f}") if b["fn"] else ("-", "-")
        print(f"  {k:>4.0f}{q:>6.2f}{tk['lm'] * 1e6:>8.0f}{margin:>9.3f}{f1:>8}{f2:>8}{im:>9.2f}{td:>8}  {'可用' if ok else '-'}")
    if not llc["feasible"]:
        print("\n  存在增益不可达的工况，后续结果省略")
        return

    head("B2", "FHA 工作点（均须在感性区）")
    print(f"  {'Vin':>5}{'负载':>6}{'M':>8}{'fs kHz':>9}{'边界kHz':>9}{'相角':>7}{'Im_pk':>8}{'Ir rms':>8}{'td_min ns':>11}")
    for p in llc["points"]:
        print(f"  {p['vin']:>5.0f}{p['load'] * 100:>7.0f}%{p['m']:>8.3f}{p['fs'] / 1e3:>9.1f}{p['edge'] * t['fr'] / 1e3:>10.1f}"
              f"{p['phase']:>9.0f}{p['im_pk']:>9.2f}{p['ir']:>8.2f}{p['t_dead_min'] * 1e9:>10.0f}")
    row("控制器频率限值", f"{llc['fs_min'] / 1e3:.0f} - {llc['fs_max'] / 1e3:.0f} kHz", "超过上限转 burst")
    row("fs_min 变容性的负载", f"{llc['load_cap'] * 100:.0f}%", f"限流对应 {llc['load_ocp'] * 100:.0f}% 负载，须先动作")

    head("B3", "ZVS 与死区")
    row("节点电荷", f"{C_NODE * VBUS_LLC_MAX * 1e9:.0f} nC", f"(2 x {LLC_MOS['coss_tr'] * 1e12:.0f} + {C_STRAY * 1e12:.0f}) pF x {VBUS_LLC_MAX:.0f} V")
    row("最小励磁峰值 / 最小死区", f"{llc['im_min']:.2f} A / {llc['t_dead_min'] * 1e9:.0f} ns", f"设定 {T_DEAD * 1e9:.0f} ns")
    row("该死区允许的 Lm 上限", f"{llc['lm_max'] * 1e6:.0f} uH", f"含 {ZVS_MARGIN} 倍裕量")

    head("B4", "谐振电容、半桥、同步整流、输出电容")
    row("Ir 最大有效值 / 限流峰值", f"{llc['ir_max']:.2f} / {llc['i_ocp']:.1f} A")
    row("Cr 峰值 正常 / 限流", f"{llc['vcr_pk']:.0f} / {llc['vcr_ocp']:.0f} V", f"交流 {llc['vcr_ac']:.0f} Vrms，单只 {llc['ir_max'] / 2:.2f} Arms")
    row("半桥 MOS", f"Irms={llc['ir_max'] / math.sqrt(2):.2f} A  Vds={VBUS_LLC_MAX:.0f} V", LLC_MOS["name"])
    row("同步整流", f"Irms={llc['isr_rms']:.1f} A  Ipk={llc['isr_pk']:.1f} A  VR={llc['vsr']:.0f} V", f"选 {llc['out']['sr_v']:.0f} V")
    row("输出电容", f"Irip={llc['ico']:.2f} A  ESR <= {llc['esr_req'] * 1e3:.1f} mΩ", f"{VO_RIPPLE_PP:.0%} Vo 纹波")

    head("B5", "磁芯")
    for name, x in llc["xfmrs"].items():
        flag = " <- 选用" if name == CORE_XFMR else ""
        row(f"主变 {name}", f"Bmax={x['b_max'] * 1e3:.0f} mT  Ku={x['ku']:.2f}  {x['p_core']:.2f}+{x['p_cu']:.2f} W  dT={x['dt']:.0f} K",
            f"气隙约 {x['gap'] * 1e3:.2f} mm{flag}")
    l = llc["lrm"]
    row(f"谐振电感 {CORE_LR}", f"{l['n']}T  Bac={l['b_ac'] * 1e3:.0f}  B限流/短路={l['b_ocp'] * 1e3:.0f}/{l['b_short'] * 1e3:.0f} mT  Ku={l['ku']:.2f}  {l['p']:.2f} W  dT={l['dt']:.0f} K",
        f"气隙约 {l['gap'] * 1e3:.2f} mm")
    fq = [x / 1e3 for x in l6699_timing(t)[:4]]
    row("L6699 最低/burst/饱和/启动", " / ".join(f"{x:.0f}" for x in fq) + " kHz",
        f"CF {CF * 1e12:.0f}p RFmin {RF_MIN / 1e3:.1f}k RFmax {RF_MAX / 1e3:.2f}k RSS {R_SS / 1e3:.0f}k")

    head("C", "EMI 滤波器初估")
    qp, av = cispr_b(emi["f"])
    row("首个入带谐波", f"{emi['h']} x {FSW_PFC / 1e3:.0f} = {emi['f'] / 1e3:.0f} kHz", f"限值 QP {qp:.1f} / AV {av:.1f}，目标 {emi['target']:.1f} dBuV")
    row("差模 无滤波 / 需衰减", f"{emi['v_dm0']:.0f} dBuV / {emi['att_dm']:.0f} dB", f"其中线侧 X2 提供 {emi['att_dm_cx']:.0f} dB")
    row("差模转折频率 / 电感", f"{emi['f_dm'] / 1e3:.1f} kHz / >= {emi['l_dm'] * 1e6:.0f} uH", f"选 {L_DM * 1e6:.0f} uH -> {emi['v_dm']:.0f} dBuV")
    row("共模 无滤波 / 需衰减", f"{emi['v_cm0']:.0f} dBuV / {emi['att_cm']:.0f} dB", f"假设对 PE 寄生 {C_PAR_CM * 1e12:.0f} pF")
    row("共模转折频率 / 电感", f"{emi['f_cm'] / 1e3:.1f} kHz / >= {emi['l_cm'] * 1e3:.1f} mH", f"选 {L_CM * 1e3:.0f} mH -> {emi['v_cm']:.0f} dBuV")
    row("X2", f"{CX_LINE * 1e6:.2f} + {CX_CONV * 1e6:.2f} uF", f"放电 {R_XDIS / 1e3:.0f} kΩ，2 s 后 {emi['v_x2s']:.0f} V；230V 满载位移因数 {emi['pf_x']:.4f}")
    row("Y（I 类，接 PE）", f"2 x {CY_LINE * 1e9:.1f} + {CY_PS * 1e9:.1f} nF -> {emi['leak1'] * 1e3:.2f} mA", f"3.5 mA 对应标称总量 <= {emi['cy_max1'] * 1e9:.1f} nF")
    row("Y（II 类，无 PE）", f"{CY_PS_CLASS2 * 1e9:.1f} nF -> {emi['leak2'] * 1e3:.3f} mA", f"0.25 mA 对应标称总量 <= {emi['cy_max2'] * 1e9:.2f} nF")

    head("D", "损耗与效率")
    for title, d in (("PFC @85VAC", pfc), (f"LLC @{VBUS:.0f}V", llc)):
        row(title, "  ".join(f"{k} {v:.1f}" for k, v in d["losses"].items()) + " W", f"效率约 {d['eta'] * 100:.1f}%")
    row("整机估算 @85VAC", f"{pfc['eta'] * llc['eta'] * 100:.1f}%", "只是预算，不能当实测写")


def plot(llc, path):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        return False
    plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "Noto Sans CJK SC", "DejaVu Sans"]
    plt.rcParams["axes.unicode_minus"] = False
    ink, ink2, grid = "#191919", "#666666", "#e7e7e7"
    t = llc["t"]
    fns = [0.35 + 0.002 * i for i in range(626)]
    fig, ax = plt.subplots(figsize=(9, 5.4), dpi=150)
    for load, color in ((0.1, "#84b9f3"), (0.5, "#338ced"), (1.0, "#1b64be"), (2.0, "#0e3d7e")):
        ax.plot([f * t["fr"] / 1e3 for f in fns], [gain(f, t["k"], t["q"] * load) for f in fns],
                color=color, lw=2, label=f"{load:.0%} 负载（Q={t['q'] * load:.2f}）")
    qs = [0.02 * i for i in range(1, 160)]
    edge = [inductive_edge(t["k"], q) for q in qs]
    ax.plot([e * t["fr"] / 1e3 for e in edge], [gain(e, t["k"], q) for e, q in zip(edge, qs)],
            color="#dc3c3d", lw=1.5, ls="--", label="容性/感性边界（左侧禁入）")
    m_hi, m_lo = (2 * llc["n"] * llc["vo_eff"] / v for v in (VBUS_LLC_MIN, VBUS_LLC_MAX))
    ax.axhspan(m_lo, m_hi, color="#efefef", zorder=0)
    ax.text(159, (m_lo + m_hi) / 2, f"所需增益 {m_lo:.2f}-{m_hi:.2f}", ha="right", va="center", color=ink2, fontsize=9)
    for f, name in ((llc["fs_min"], "fs_min"), (t["fr"], "fr"), (llc["fs_max"], "fs_max")):
        ax.axvline(f / 1e3, color=ink2, lw=0.8, ls=":")
        ax.text(f / 1e3 + 0.7, 2.13, f"{name} {f / 1e3:.0f}", color=ink2, fontsize=9)
    ax.set(xlim=(35, 160), ylim=(0.4, 2.2), xlabel="开关频率 (kHz)", ylabel="归一化增益 M = 2nVo/Vin")
    ax.set_title(f"半桥 LLC 的 FHA 增益：{llc['vo']:.0f}V/{llc['io']}A，k={t['k']:.1f}，满载 Q={t['q']:.2f}",
                 loc="left", color=ink, fontsize=12)
    ax.grid(color=grid, lw=0.6)
    ax.tick_params(colors=ink2)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.legend(facecolor="white", edgecolor="none", framealpha=1, fontsize=9, loc="upper right", bbox_to_anchor=(1.0, 0.95), labelcolor=ink)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)
    return True


def main():
    ap = argparse.ArgumentParser(description="300W PFC + LLC 参数化计算")
    ap.add_argument("--vo", type=int, choices=sorted(OUTPUTS), default=VO_SELECT)
    ap.add_argument("--no-plot", action="store_true")
    args = ap.parse_args()
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8")
    self_test()
    llc = design_llc(OUTPUTS[args.vo])
    pfc = design_pfc(llc["p_in"], llc.get("i_bus_hf", 0.0))
    emi = design_emi(pfc["p_in"])
    report(pfc, llc, emi)

    head("自检", "设计断言")
    checks = run_checks(pfc, llc, emi)
    for ok, name, detail in checks:
        print(f"  {'PASS' if ok else 'FAIL'}  {name}: {detail}")
    failed = [c for c in checks if not c[0]]
    print(f"\n结果: {len(checks) - len(failed)}/{len(checks)} 项通过" + ("" if not failed else "，设计不成立，请改参数"))

    if not args.no_plot and llc["feasible"]:
        path = os.path.join(HERE, "llc_fha_gain.png")
        print(f"增益曲线: {path}" if plot(llc, path) else "未安装 matplotlib，跳过增益曲线")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
