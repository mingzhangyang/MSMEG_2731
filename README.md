# MSMEG_2731

*Mycolicibacterium smegmatis* MC2 155 的 MSMEG_2731 蛋白（UniProt **A0QVX6**，454 aa）功能研究的数据与分析脚本。

这个库放的是可以复算的东西：序列、同源序列、脚本和脚本跑出来的原始输出。结论和推理写在另外的研究报告里，不在这里。

## 目录

| 路径 | 内容 |
|---|---|
| `data/seq/A0QVX6.fasta` | 查询序列，454 aa，取自 UniProt REST（`rest.uniprot.org/uniprotkb/A0QVX6.fasta`） |
| `data/homologs/PF03993_homologs.fasta` | 9 条 DUF349（Pfam PF03993）同源序列，取自 UniProt 按 `xref:pfam-PF03993` 检索，去重后保留 |
| `data/alphafold/prediction_api_A0QVX6.json` | AlphaFold DB 接口返回的模型元数据记录（不含坐标，见下） |
| `scripts/` | 10 个分析脚本，纯 Python + Biopython 1.88 |
| `results/` | 每个脚本的原始输出 |

## 复算

```bash
pip install biopython
Q=data/seq/A0QVX6.fasta
H=data/homologs/PF03993_homologs.fasta

python3 scripts/crc.py    $Q      # 长度、CRC64、分子量，与 UniProt 对校
python3 scripts/an.py     $Q      # pI、GRAVY、分段电荷、Kyte-Doolittle 疏水窗、Walker A 基序扫描
python3 scripts/rep.py    $Q      # 自比对找内部重复的周期
python3 scripts/rep2.py   $Q      # 重复单元两两局部比对 + 200 次打乱求 Z 值
python3 scripts/hm.py     $Q      # Eisenberg 疏水矩、Chou-Fasman 螺旋倾向
python3 scripts/period.py $Q      # 疏水面周期谱、七肽 a/d 位疏水性（判断是否为卷曲螺旋）
python3 scripts/seg.py    $Q      # 分段的 Pro/Gly 分布与净电荷
python3 scripts/cons.py   $Q $H   # 中心星状 BLOSUM62 比对，逐位点保守性，不变位点
python3 scripts/cons2.py  $Q $H   # 9 条中 ≥7 条相同的位点
python3 scripts/face.py   $Q      # 同一螺旋面（i±3,4,7,11）埋藏性检验
```

脚本都从命令行参数读取文件，没有写死路径。`results/` 里的输出就是上面这些命令跑出来的。

## 几个主要的数值结果

来自 `results/`，不是从文献抄的：

- 长度 454，CRC64 `5B609086B8746320`，分子量 49,735.2 Da —— 三项都与 UniProt 一致。
- 全长 pI 7.07，GRAVY −0.748。正电荷集中在两端尾巴（1–68 位 pI 11.70，净 +5；374–454 位 pI 9.30），保守核心 143–384 位净电荷为负。
- 19 残基疏水窗最大值 0.97，低于跨膜段的阈值（约 1.6）—— 没有跨膜段。
- 全序列**没有** Walker A / P-loop 基序（`G....GK[ST]` 和 `[AG]....GK[ST]` 都搜不到）。
- 三段串联重复，周期约 78 残基：U1(143–228)、U2(229–306)、U3(307–384)，两两比对打乱 Z 值 6.1 到 11.9。
- 重复区七肽 a/d 位平均疏水性只有 0.08–0.21，远低于真正卷曲螺旋的 >0.8 —— 是螺旋束，不是卷曲螺旋。
- 9 条同源序列中 8 个位点完全不变：**L145, E169, W224, K287, W301, K333, W362, G366**。保守核心正好就是那三段重复；N 端富含 Pro/Arg 的碱性尾巴是放线菌特有的。

## AlphaFold 坐标：缺

`data/alphafold/prediction_api_A0QVX6.json` 是接口返回的元数据，里面有置信度的汇总数字（模型 AF-A0QVX6-F1 第 6 版，2025-08-01，覆盖 1–454 位，平均 pLDDT 87.0），但**没有坐标**。

坐标和逐残基 pLDDT 在 `alphafold.ebi.ac.uk/files/` 下的文件里，这些文件在本研究环境里取不到（对方服务器返回 403）。需要手动下载后放进 `data/alphafold/`：

- `AF-A0QVX6-F1-model_v6.pdb` 或 `.cif` —— 坐标
- `AF-A0QVX6-F1-confidence_v6.json` —— 逐残基 pLDDT
- `AF-A0QVX6-F1-predicted_aligned_error_v6.json` —— PAE

有了坐标才能做的事：用真实溶剂可及性替换 `face.py` 那个间接的螺旋面检验、定出真实的螺旋边界、确定每个重复单元是两条还是三条螺旋、量出棒状体的实际长度和弯曲、画表面电荷分布、核对低置信度残基是不是就是 1–68 位那段尾巴。

## 来源与说明

序列和同源序列来自 UniProt，结构元数据来自 AlphaFold DB，二者都按原样保存、未做改动。脚本是为这项研究写的。

`results/` 里的数字是计算结果，不是数据库注释。GenBank 对这个蛋白的 "ATPase involved in DNA repair" 注释没有实验支持，判断依据写在研究报告里。

## 结构分析（坐标到手之后）

坐标文件由 Mingzhang 从 AlphaFold DB 下载后放入 `data/alphafold/`。四个脚本在此基础上做了结构计算：

```bash
M=data/alphafold/AF-A0QVX6-F1-model_v6.pdb
python3 scripts/struct1.py $M data/seq/A0QVX6.fasta   # 核对模型身份、逐残基 pLDDT、phi/psi 二级结构
python3 scripts/struct2.py $M                          # Shrake-Rupley 溶剂可及性、保守位点埋藏性、空间聚集检验
python3 scripts/struct3.py $M                          # 三段重复的叠合、分子尺寸、表面电荷
python3 scripts/struct4.py $M                          # 螺旋接触图、保守表面是否每个重复各有一份
```

主要结果（见 `results/struct*.txt`）：

- 模型序列与 UniProt A0QVX6 **完全一致**，454 残基连续编号，平均 pLDDT 87.03，与接口元数据给的 87.0 相符。
- 无序段是 **1–53 位**（平均 pLDDT 45.6），另有 391–399 位一段低置信环和最后 5 位。69 位以后全部有序。
- 二级结构 71.6% 螺旋、5.1% 伸展（都在无序尾巴里，核心区无 β 折叠）—— 全 α。
- 三段重复**真的叠合**：R1(142–216) 对 R2(217–293) 的 CA RMSD 1.62 Å（74 对），R2 对 R3(294–369) 2.26 Å（76 对），R1 对 R3 3.11 Å。同一折叠重复三次。
- 每个重复 = 一条长螺旋（48–51 残基）+ 一条短螺旋（17–18 残基）。长螺旋 H3–H5–H7 首尾相接，短螺旋各自夹在两条长螺旋之间，构成**直线型螺旋螺线管**：三个重复的中心沿长轴位于 −51.7、−4.2、+44.6 Å，偏离轴线仅 3–8 Å，每个重复升程约 48 Å。
- 尺寸：重复核心 142–384 长 **17.4 nm**；有序部分端到端 **23.8 nm**（P64 到 G424）。
- C 端 H10(397–422) + H11(426–453) 构成一个**独立的双螺旋模块**，与分子其余部分的 CA 接触数为 **0**，由 391–399 位那段低置信环系住 —— 是单独的结构域，不是无序尾巴。
- 8 个不变位点**不聚成一个位点**（平均两两距离 68.4 Å，随机对照 83.1 ± 15.8 Å，Z = −0.93），而是分成三簇、每个重复一簇。28 个高保守位点里 17 个埋藏、4 个暴露 —— 家族保守性主要是折叠核心。
- 4 个暴露的保守位点里，**W224 全家族不变、相对溶剂可及度 41%**，周围 12 Å 内有 5 个暴露的碱性残基（R217, K218, K225, R231, R210），是分子里唯一明显的碱性表面。叠合显示 R2、R3 在这个位置**没有对应残基** —— 这个位点只有一份，不是三份。
- 暴露的 K/R 与 D/E 沿长轴分布的中位数相近（+15.4 与 +20.8 Å），核心区没有分离出来的碱性面；正电荷集中在两端（1–53 位净 +6，370–454 位净 +7）。
