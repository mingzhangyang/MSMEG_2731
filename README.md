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
