# 300W 市电 PFC + LLC 谐振 AC-DC 电源设计（100–240VAC → 390V → 48V/6.25A）

> [!CAUTION]
> **高压致命安全警告**：本设计涉及 **100–240VAC 市电与 390V 直流高压母线**（电容储能约 50–75J，足以致命）。没有完成 [市电高压实验安全与EMC整改速查手册.md](市电高压实验安全与EMC整改速查手册.md) 检查表，且缺乏隔离变压器、限流电源、差分探头、放电回路与双人监护条件时，**严禁接市电上电调试**！动手接触电路前必须用万用表确认母线电压 < 5V。
>
> **状态声明**：本项目目前为**纸面计算、Python/C 数值核算与 LTspice 仿真阶段**，**尚未画板、尚未打样、尚未上电实测**。所有效率、损耗、温升、环路裕度与启动/短路波形均为理论计算或仿真结果，**不是硬件实测数据**。

## 规格与方案概要

- 输入：100–240VAC（50/60Hz），母线 390V DC，输出 48V / 6.25A（300W）
- 控制方案：**UCC28180**（CCM Boost PFC，65 kHz）+ **L6699**（半桥 LLC 谐振，变频）+ **UCC24624**（同步整流）
- 谐振腔：Lr = 58 µH，Lm = 290 µH，Cr = 44 nF（2×22 nF），变压器 Np:Ns:Ns = 33:8:8，fr ≈ 99.6 kHz
- 关键注意：L6699 的 ISEN 脚**禁止加整流**（否则防容性区保护失效）；启动头几个周期与 PFC 高压侧 PM（当前仿真 14–18°）仍属待验证/待优化项，详见基线与环路文档。

## 参考资料与许可证

- 设计推导与控制参考：TI / ST 官方公开数据手册（UCC28180、L6699、UCC24624、IPP60R280CFD7）及 *Fundamentals of Power Electronics*（Erickson & Maksimovic）理论方法；本仓库**不包含**原厂 PDF 数据手册副本。
- `参考资料_100W充电器/` 为前期自拟的方案/BOM/计划模板草稿（非商用产品资料）。
- 本仓库自有文档、计算脚本、C 行为模型与 LTspice 网表采用 **MIT** 许可证（见 [LICENSE](LICENSE)）。

## 本地复现与验证命令

```powershell
# 38 项设计核算自检
python pfc_llc_300w_calc.py

# 谐振变压器交流损耗计算
python llc_xfmr_rac.py

# L6699 LLC 启动与短路 C 行为仿真（编译产物放临时目录）
gcc -O2 -o "$env:TEMP\llc_sim.exe" llc_l6699_sim.c -lm
& "$env:TEMP\llc_sim.exe" scan=48

# LTspice 批处理仿真（建议先复制 .cir 到临时目录再跑，避免残留大文件 .raw）
D:\LTspice\LTspice.exe -b LLC_300W_48V_ZVS_Tran.cir
D:\LTspice\LTspice.exe -b LLC_300W_Fault_Startup_Tran.cir
D:\LTspice\LTspice.exe -b PFC_300W_CCM_Avg_Loop.cir
D:\LTspice\LTspice.exe -b PFC_300W_Line_Tran.cir
```
