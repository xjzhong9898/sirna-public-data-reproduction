[README.md](https://github.com/user-attachments/files/35914615/README.md)
# siRNA Public Data Reproduction Skill

公开 siRNA 数据的 Python 复现与探索分析。可以安装为 Codex Skill，也可以直接运行命令行。

| 入口 | 输入 | 结果 |
| --- | --- | --- |
| `cytosolquant` | 作者处理的MATLAB矩阵 | 剂量响应复现；按实验留出的预测与质量阈值敏感性 |
| `rnaseq` | 3′ Salmon NumReads + GTF，或整数基因计数 | 在靶与转录扰动复现；阈值和保留样本分组敏感性 |

每次运行输出两张图（PNG、SVG、PDF）、图表源数据、输入校验、配置快照、随机种子和软件版本，使用CPU计算。

## 输出示例

以下均为本项目根据公开数据生成的探索分析图。原数据来源与复现锚点见后文。

单细胞数据：按实验留出的预测误差与质量阈值敏感性。

![单细胞剂量预测与质量阈值敏感性](assets/cytosol-exploration.png)

小鼠肝脏数据：在靶效应、非靶转录扰动及保留样本分组敏感性。

![在靶效应与转录扰动分析](assets/rnaseq-exploration.png)

## 安装

推荐Python 3.12。在仓库根目录执行：

```bash
python -m venv .venv
```

Windows PowerShell：

```powershell
.\.venv\Scripts\Activate.ps1
python -m pip install -r requirements.txt
```

macOS / Linux：

```bash
source .venv/bin/activate
python -m pip install -r requirements.txt
```

仅运行单细胞入口可使用 `requirements-cytosol.txt`。依赖版本来自本地验证环境，完整操作系统组合尚未全部验证。

作为Skill使用：将整个 `sirna-public-data-reproduction` 目录复制到 `~/.codex/skills/`，然后调用：

```text
使用 $sirna-public-data-reproduction，先核查数据设计和下载计划，再复现锚定结果并增加一个探索分析。
```

## 案例一：单细胞剂量响应

来源：[CytosolQuant](https://github.com/WittrupLab/CytosolQuant)，固定版本 `4655a1f902d80709780f0279c1ae8d560bc58d5c`。对应[Hedlund等，2023](https://doi.org/10.1038/s41467-023-36752-1)，对照图5a、5c、5d。最小输入为7个处理矩阵，共39,796,138字节（约38 MiB）。建议预留300 MB磁盘、2 GB内存；本地分析约数十秒，实际耗时取决于环境。

```bash
python scripts/reproduce.py plan --config examples/cytosolquant.json --data-root data/cytosolquant
python scripts/reproduce.py fetch --config examples/cytosolquant.json --data-root data/cytosolquant
python scripts/reproduce.py audit --config examples/cytosolquant.json --data-root data/cytosolquant
python scripts/reproduce.py run --config examples/cytosolquant.json --data-root data/cytosolquant --output runs/cytosol-001
```

已有数据时用 `--data-root` 指向其根目录，再执行 `audit` 与 `run`。含空格路径用双引号括起。

## 案例二：Marc1转录组

来源：[GSE285764](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE285764)，对应[Nikan等，2025](https://doi.org/10.1093/nar/gkaf692)，复现锚点为图11A最高剂量的转录响应趋势。32份小鼠肝脏定量文件与Ensembl 96注释共79,169,742字节（约76 MiB）。建议预留1 GB磁盘、4 GB内存；计数模型通常需数分钟。

```bash
python scripts/reproduce.py plan --config examples/marc1.json --data-root data/marc1
python scripts/reproduce.py fetch --config examples/marc1.json --data-root data/marc1
python scripts/reproduce.py audit --config examples/marc1.json --data-root data/marc1
python scripts/reproduce.py run --config examples/marc1.json --data-root data/marc1 --output runs/marc1-001
```

样本表 `examples/samples/marc1.csv` 明确列出主模型、对照与保留样本。32份进入统一基因过滤及描述性分组敏感性，预先定义的20份进入主计数模型。

## 更换数据与手动下载

复制JSON配置和样本表，修改路径、靶基因、对比、分组、阈值和种子。字段见[输入契约](references/input-contracts.md)。下载清单逐文件提供HTTPS地址、相对路径、字节数和SHA256，Git blob校验值可选。

RNA-seq支持基因×样本的整数CSV：设置 `input.format=gene_counts` 和 `input.counts_file`，更新清单与样本表。该分支通过小型输入测试；完整真实案例使用3′ Salmon。全长RNA-seq的转录本估计计数需另行选择长度校正方法。

单细胞适配器支持指定CytosolQuant字段结构及1—2条序列；其他成像格式需新增适配器。新数据的锚定图、统计单位及模型设计应重新确定。

下载失败时，程序列出直接URL、目标路径、字节数和校验值。手动保存后执行 `audit`。已存在但校验失败的文件会保留并报错，另存或移走后再下载。程序跳过已校验文件，不覆盖原结果；未实现断点续传。

## 验证

离线测试：

```bash
python -m unittest discover -s tests -v
```

两个案例跑完后，可与原分析的关键数值对照：

```bash
python scripts/check_regression.py --cytosol-output runs/cytosol-001 --rnaseq-output runs/marc1-001
```

方法、差异和参考数值见[方法与预期结果](references/methods-and-expected.md)。GitHub Actions运行离线测试；完整数据重跑按上述命令执行。交付前的验证记录见[VALIDATION.md](VALIDATION.md)。

## 上传GitHub

压缩包内 `sirna-public-data-reproduction/` 是仓库根目录。可以把其中内容上传到新建空仓库，或在该目录执行：

```bash
git init -b main
git add .
git commit -m "Add public siRNA reproduction skill"
```

随后在GitHub新建空仓库，按页面指引添加远程并推送。`.gitignore` 已排除 `data/`、`runs/` 等本地文件。本交付未创建远程仓库或推送代码。

## 来源和许可

脚本与文档采用[MIT](LICENSE)。第三方数据、论文和依赖保留各自条款，见[NOTICE](NOTICE)。仓库包含脚本、配置、公开样本标签和参考数值；矩阵、注释压缩包和论文全文通过原数据源获取。
