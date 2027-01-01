# biocrate

面向生物信息学项目的 Python 数据处理工具库，提供酶学注释、反应清洗、数据库访问、序列与结构处理及数据集准备等操作。支持 Python 3.10 及以上版本。导入 `biocrate` 时不会预加载 NumPy、Biopython、RDKit 或 pandas。

## 安装

在仓库根目录运行以下命令，按用途选择一条。

```bash
python -m pip install -e .                 # 基础功能
python -m pip install -e ".[chem]"         # 加装 RDKit
python -m pip install -e ".[parquet]"     # 加装 Parquet 读写依赖
python -m pip install -e ".[openbabel]"    # 加装 Open Babel
python -m pip install -e ".[all,dev]"      # 开发、测试及全部化学功能
```

## 快速开始

下面的示例使用临时目录，无需下载数据。它把 FASTA 中的重复序列合并，保存 ID 映射，再按原始行号划分训练集和测试集。

```python
from pathlib import Path
from tempfile import TemporaryDirectory

from biocrate import data, io

with TemporaryDirectory() as folder:
    root = Path(folder)
    source = root / "proteins.fa.gz"
    io.write_fasta(source, {"p1": "MKT", "p2": "MKT", "p3": "AGV"})

    unique, id_map = data.deduplicate_sequences(io.iter_fasta(source))
    io.write_fasta(root / "unique.fa", unique)
    io.write_json(root / "id_map.json", id_map)
    train, test = data.group_split(id_map.values(), test_fraction=0.5, seed=42)

    assert unique == {"p1": "MKT", "p3": "AGV"}
    assert io.read_json(root / "id_map.json")["p2"] == "p1"
    assert (0 in train) == (1 in train)
```

去重忽略空白和大小写，以首次出现的 ID 为代表。相同的 ID 会报错。
`group_split` 按**不同组的数量**计算比例，至少需要两个非空组。返回的行号从 0 开始。
要隔离同源序列，请按样本顺序传入同源簇 ID。完全相同的序列去重不能代替同源聚类。

## 按任务找接口

从 `biocrate` 导入功能模块，再通过模块调用函数。例如，使用 `from biocrate import io` 后，调用 `io.read_fasta(path)`。也可以直接从所属模块导入函数，如 `from biocrate.io import read_fasta`。

包顶层仅公开下表中的十个功能模块、版本号 `__version__` 和 C 扩展状态 `HAS_C`。核酸处理和测序质控分别位于 `sequence.nucleotide` 和 `sequence.qc`。

| 模块 | 功能 | 常用入口 |
| --- | --- | --- |
| `io` | 文件读写、路径与格式转换 | `read_fasta`、`iter_tsv`、`write_csv`、`iter_jsonl`、`write_structure` |
| `sequence` | 序列统计、翻译和成对比对 | `sequence_stats`、`translate_sequence`、`align_pairwise` |
| `sequence.nucleotide` | DNA 和 RNA | `transcribe`、`back_transcribe`、`six_frame_translation`、`count_kmers` |
| `sequence.qc` | 测序与组装质控 | `fastq_stats`、`assembly_stats` |
| `protein` | 蛋白质完整结构、链与残基 | `extract_sequence`、`map_residues`、`ca_contacts`、`select_structure` |
| `pocket` | 口袋选择、几何、编号映射和导出 | `Pocket`、`extract_ligand_pockets`、`read_p2rank`、`extract_structure` |
| `molecule` | 分子性质、指纹与构象 | `canonicalize_smiles`、`molecular_properties`、`generate_conformer` |
| `enzyme` | 酶分类、催化注释、辅因子与动力学 | `parse_ec_number`、`parse_enzyme_annotation`、`convert_kcat` |
| `reaction` | 反应清洗、配平检查、映射与变化分析 | `reaction_key`、`balance_report`、`reaction_center` |
| `data` | 数据库、清洗与配对 | `iter_uniprot_entries`、`iter_reaction_audit`、`deduplicate_pairs`、`split_double_cold` |
| `metrics` | 分类、回归与检索 | `evaluate_binary_classification`、`evaluate_regression`、`evaluate_retrieval` |
| `core` | 公共常量与编码 | `atomic_number`、`atomic_mass`、`one_hot_encode`、`constants` |

## 公共常量

从 `biocrate.core.constants` 导入共享常量。 `DNA_BASES`、`RNA_BASES` 只包含确定碱基，`DNA_IUPAC_ALPHABET` 和 `RNA_IUPAC_ALPHABET` 还包含歧义码。`STANDARD_AMINO_ACIDS` 与 `AMINO_ACID_3_TO_1`、`AMINO_ACID_1_TO_3` 都基于标准 20 种氨基酸。`PROTEIN_BACKBONE_ATOM_NAMES` 按 N、CA、C、O 排列，`HYDROGEN_ELEMENT_SYMBOLS` 用于筛选重原子。

结构中的水残基代码和默认脱溶剂名单各自定义。EC 类别和动力学单位、反应 SMILES 分隔符、结构文件后缀与数据库端点在对应的功能模块中维护。

## 文件读写

函数名使用 `snake_case`，公开数据类使用 `PascalCase`。文件路径放在第一个参数，转换函数按输入、输出顺序传参。

| 前缀 | 行为 | 示例 |
| --- | --- | --- |
| `read_` | 一次读取并返回数据 | `io.read_fasta(path)` 返回字典 |
| `iter_` | 逐条产出记录 | `io.iter_fasta(path)` 返回迭代器 |
| `write_` | 写入目标文件 | `io.write_json(path, data)` |
| `append_` | 追加内容 | `io.append_jsonl(path, record)` |
| `fetch_` | 联网并返回内存中的数据 | `data.fetch_uniprot_fasta(accession)` |
| `download_` | 下载到当前目录并返回文件名 | `data.download_rcsb_pdb(pdb_id)` |
| `*_to_*` | 按名称指定的方向转换 | `io.fasta_to_json(source, destination)` |

### 读取、覆盖与追加

```python
from pathlib import Path
from tempfile import TemporaryDirectory
from biocrate import io

with TemporaryDirectory() as folder:
    path = Path(folder) / "records.jsonl.gz"
    io.write_jsonl(path, ({"id": i} for i in range(2)))
    io.append_jsonl(path, {"id": 2})
    assert list(io.iter_jsonl(path)) == [{"id": 0}, {"id": 1}, {"id": 2}]

    io.write_jsonl(path, [{"id": 3}])
    assert list(io.iter_jsonl(path)) == [{"id": 3}]
```

- **FASTA** 使用 `read_fasta`、`iter_fasta` 和 `write_fasta`。标题默认取首词，`full_header=True` 保留完整标题。迭代保留重复 ID，读取为字典或转 JSON 时拒绝重复键。序列内空白会移除，空标题、首条标题前的序列和无效 UTF-8 会报错。
- **FASTQ** 使用 `iter_fastq` 和 `write_fastq`，每条记录为 `(标题, 序列, 原始 Phred+33 质量字符串)`。标题规则同 FASTA。
- **JSON** 使用 `read_json` 和 `write_json`。写入使用 UTF-8、两空格缩进和末尾换行。读写均拒绝非有限数值。请先把日期、UUID、数据类转为 JSON 可序列化的值。
- **JSONL** 使用 `iter_jsonl`、`write_jsonl`、`append_jsonl` 和 `append_jsonl_many`。单条追加传入列表时整个列表占一行。批量追加只检查一次原文件末尾，写入中途失败可能留下此前已追加的记录。读取跳过空行，解析错误包含物理行号。
- **结构与分子** 使用 `read_structure`、`write_structure(path, structure)` 和 `iter_sdf`、`read_sdf`、`write_sdf`。SDF 依赖 RDKit。`iter_sdf` 产生 `(1 基记录号, Mol 或 None)`。`read_sdf` 遇到坏记录会报错。`write_sdf` 写入分子和公共属性，并检查异构 SMILES。部分立体标记或自动生成的二维坐标会改变读回结果，必要时用保留字段 `BIOCRATE_STEREO_V1` 辅助恢复。请用默认的 `read_sdf` 或 `iter_sdf` 读取，第三方软件可能忽略该字段。
- **文本** 使用 `read_text`、`write_text`、`append_text`、`iter_lines`、`read_lines` 和 `write_lines`。逐行读写保留首尾空白，读取仅移除行尾换行。
- **表格** CSV/TSV 默认保留字符串（包括编号的前导零）。`columns=` 按名称选列。`null_value="\\N"` 等显式空值标记可区分 `None` 与空字符串。`read_parquet` 和 `write_parquet` 需要可选的 `.[parquet]`，输入或输出为 pandas DataFrame。
- **索引** `index_fasta` 与 `index_jsonl` 为未压缩文件记录字节偏移。配合 `read_indexed_fasta` 和 `read_indexed_jsonl` 按主 ID 或 0 基记录号读取。源文件变化后应重建索引。
- **存储** `read_pickle`、`write_pickle` 读写 Pickle。`read_lmdb` 按键读取，`read_lmdb_many` 保留请求顺序，`iter_lmdb_items` 按字节序流式读取键值。LMDB 读取使用只读打开，写入单次事务。字符串键使用 UTF-8，整数键使用十进制字符串，单次写入拒绝编码后冲突。只读取可信的 Pickle 和 LMDB。
- **路径** 使用 `make_dir`、`file_stem`、`file_sha256`、`generate_uuid`、`list_files_recursive`、`uniprot_id_to_path` 和 `pdb_id_to_path`。后两者可传 `directory_only=True` 或 `extension="pdb"`。

FASTA、FASTQ、文本、Pickle、JSON、JSONL、CSV/TSV、PDB、mmCIF 和 SDF 按 `.gz` 后缀处理 gzip。覆盖写入使用同目录临时文件，成功后替换目标。追加和 LMDB 更新有各自的写入语义。

### 可校验的索引与分片

FASTA 的顺序读、建索引与随机读都接受 LF、CRLF、CR，以及无末尾换行的记录。由旧版本生成的 CR 换行索引需要用 `write_file_index` 重建。未受影响的旧索引可以继续打开。

对长期保存的 FASTA 或 JSONL 索引，使用 `io.write_file_index(index_path, source, format="fasta")`，再在 `with io.open_indexed_file(source, index_path) as records:` 内按 ID 或 0 基行号访问。打开时核对源字节的 SHA-256。同一打开句柄上的后续读取复用已验证的文件，并检查读取期间的文件状态。未压缩的索引源文件支持 `fasta` 和 `jsonl`，索引 JSON 本身支持 gzip。

`data.write_jsonl_shards(directory, records, size=...)` 在同级临时目录准备完整批次，随后发布到新建或原有空目录。失败后可重试整个批次。成功目录中有按顺序命名的 JSONL 分片和 `manifest.json`，清单记录分片行数及 SHA-256。使用 `data.read_shard_manifest(directory)` 校验后按清单顺序读取。

### 格式转换

转换函数从 `biocrate.io` 或 `biocrate.io.converters` 导入。

| 输入 | 可用转换 |
| --- | --- |
| FASTA、JSON | `fasta_to_json`、`json_to_fasta` |
| 结构 | `pdb_to_mmcif`、`mmcif_to_pdb`、`pdb_to_fasta`、`mmcif_to_fasta` |
| 序列与比对 | `fasta_to_embl`、`fasta_to_phylip`、`fasta_to_nexus`、`fasta_to_stockholm` |
| 分子文件 | `sdf_to_mol2`、`mol2_to_sdf`，需要 Open Babel |

PHYLIP、NEXUS 和 Stockholm 需要等长的比对序列。NEXUS 和 EMBL 默认按 DNA 校验。蛋白质必须传 `molecule_type="protein"`，RNA 传 `molecule_type="RNA"`。序列字母表有重叠，请根据数据来源指定。转换支持 gzip 输入和输出，失败时保留原目标文件。

## 序列和质控

```python
from biocrate import sequence
from biocrate.sequence import nucleotide, qc

assert sequence.sequence_stats("ACGTN")["gc_fraction"] == 0.5
assert sequence.reverse_complement("AUGC", rna=True) == "GCAU"
assert sequence.translate_sequence("ATGAAATAA", cds=True) == "MK"
assert nucleotide.transcribe("ATG") == "AUG"
assert nucleotide.count_kmers("AAACNGTT", 2, canonical=True) == {"AA": 3, "AC": 2}
assert qc.assembly_stats([4, 3, 2])["n50"] == 3
alignment = sequence.align_pairwise("ACGT", "AGT")
assert alignment[1] == "A-GT"
```

- DNA 和 RNA 显式选择，支持 IUPAC 模糊碱基，GC 比例按可能碱基加权。蛋白质序列分析限 20 种标准氨基酸。输入会移除空白并转为大写，空序列、空位和非法字符会报错。
- `translate_sequence` 要求完整密码子。`table` 指定遗传密码表，`to_stop=True` 在首个终止密码子处停止，`cds=True` 校验完整 CDS。六框翻译以 ±1、±2、±3 表示读框，忽略末尾不完整密码子。
- k-mer 允许重叠，跳过含模糊碱基的窗口。`canonical=True` 把正链词和反向互补词合并到字典序较小的键。
- 成对比对返回首个最优 Biopython 比对，采用 0 基、左闭右开坐标。局部比对无正分时返回 `None`。默认匹配 1、错配 −1、开空位 −2、延伸 −0.5，适合短序列，蛋白质也使用相同的简单评分。
- `qc.fastq_stats(path)` 返回读段数、总碱基数、平均长度、平均 Phred 值及 Q20、Q30 达标碱基比例。`qc.assembly_stats(lengths)` 接收正整数长度，计算 N50 和 L50。

## 蛋白质结构与口袋

`io.read_structure(path)` 支持 `.pdb`、`.cif`、`.mmcif` 和这些格式的 `.gz` 文件，返回可直接用于 Bio.PDB 的 `Structure`。默认使用去掉格式及压缩后缀的文件名作为结构 ID。同名文件或需要跨项目关联时，请用 `structure_id=` 指定稳定且唯一的 ID。解析保留作者链 ID、残基编号、插入码和模型编号。用 `native=False` 可显式调用 Biopython 解析器。

- `protein.extract_sequences` 返回首个模型各链的已观测氨基酸序列，`extract_sequence` 读取一条指定链。水、普通配体和未观测位置不进入序列。写 FASTA 时，空白链 ID 使用 `unnamed`。
- `protein.map_residues` 用 Biopython 将观测结构残基映射到参考蛋白序列的 0 基下标。空位为 `None`，重复片段出现等分比对时取首个结果。肽链中未能转换为单字母代码的位置保留为 `X`，比对时按字面匹配。
- `protein.ca_contacts` 返回无重复的 Cα 接触对和距离。`protein.select_structure` 按模型、链、残基或原子名复制子结构。`protein.renumber_residues` 返回重编号后的副本和旧编号到新编号的映射。

结构写出时，mmCIF 使用实体表和残基位置，PDB 用 `REMARK 999 BIOCRATE` 补充仅凭坐标记录无法恢复的归属。第三方 PDB 软件可能忽略这些备注。格式转换不保证保留完整实验头信息、所有注释或超出目标格式精度的坐标。

### 提取、处理与保存口袋

`pocket.list_ligands` 和批量口袋提取使用相同的配体判定。mmCIF 优先使用实体类型，`non-polymer` 包括游离氨基酸、离子和添加剂，水、支链糖和聚合物内部的修饰残基不单独列出。蛋白序列、Cα 接触和口袋邻域只使用肽链残基。配体候选不代表已确认的底物。

PDB 结合 `MODRES`、`SEQRES`、`TER` 推断归属，并用 `HETNAM` 和 `LINK` 识别相连的吡喃糖或呋喃糖。记录不全或直接传入外部 Bio.PDB 对象时，按异源标记和残基名回退，可能无法区分游离修饰氨基酸与链内残基。需要精确归属时优先读取含实体信息的原始 mmCIF。

下面的例子需要一份含目标配体的本地结构文件。每个同名配体实例独立提取，结果可跨多条链，半径单位是 Å。

```python
from biocrate import io, pocket

structure = io.read_structure("complex.cif.gz")
sites = pocket.extract_ligand_pockets(structure, ligand_name="ATP", radius=4.5)
if sites:
    site = sites[0]
    print(site.ligand_id, site.residue_ids)
    print(pocket.get_centroid(structure, site))
    distances = pocket.get_residue_distances(structure, site)

    io.write_json("pocket.json", site.to_dict())
    restored = pocket.Pocket.from_dict(io.read_json("pocket.json"))
    assert restored == site
    io.write_structure("pocket.cif", pocket.extract_structure(structure, restored, include_ligand=True))
```

`Pocket` 是不可变的残基选择记录，可迭代、取长度与检查成员。它保留结构 ID、模型 ID 和完整残基键，例如 `("A", (" ", 123, "B"))` 表示 A 链、编号 123、插入码 B 的标准残基，`("A", ("H_ATP", 301, " "))` 标识一个具体 ATP 实例。可选元数据包括配体键、提取半径、源中心、原始评分和来源。结构坐标由调用者单独传入。批量记录可用 `io.write_jsonl` 或 `io.write_lmdb` 保存 `site.to_dict()`。

| 操作 | 接口 |
| --- | --- |
| 配体实例 | `list_ligands`、`extract_ligand_pocket`、`extract_ligand_pockets` |
| 中心、原子和指定残基 | `extract_center_pocket`、`extract_atom_pocket`、`extract_residue_pocket`、`extract_site_pocket` |
| 原子与几何 | `get_residues`、`get_atoms`、`get_atom_coordinates`、`get_ca_coordinates`、`get_centroid`、`get_bounding_box`、`get_radius` |
| 距离与接触 | `get_residue_distances`、`get_ligand_contacts`、`get_center_distance`、`get_residue_sasa` |
| 集合处理 | `merge_pockets`、`intersect_pockets`、`subtract_pockets`、`expand_pocket`、`filter_pocket`、`split_by_chain`、`deduplicate_pockets`、`get_residue_overlap` |
| 序列和编号 | `map_to_sequence`、`map_to_uniprot`、`get_residue_indices`、`get_residue_names`、`count_residue_names`、`get_residue_segments`、`get_missing_residues` |
| 读取与导出 | `read_p2rank`、`read_fpocket`、`read_pocket_residues`、`read_pocket_centers`、`extract_structure` |

- 配体邻域用配体重原子与残基重原子之间的最短距离，中心邻域用各残基到给定点的最短距离，均含边界。几何默认使用 Bio.PDB 当前选中的无序构象及重原子，导出子结构时保留所选残基的全部构象。计算的几何中心与输入的 `site.center` 分开。
- 合并、交、差、展开和筛选会生成新选择，并清除来自原口袋的配体、中心和评分等元数据。集合比较要求结构 ID 和模型 ID 一致。多链序列映射接收 `{链 ID: 参考序列}`，返回 0 基下标。`map_to_uniprot` 使用 `data.read_residue_mapping` 的 SIFTS 映射，返回 `(UniProt ID, 1 基位置)` 或 `None`。
- `read_p2rank(path, structure)` 读取 [P2Rank 预测 CSV](https://github.com/rdk/p2rank/blob/develop/documentation/user-guide.md) 的残基 ID、中心和评分。`read_fpocket(path, structure)` 读取 [fpocket 输出](https://github.com/Discngine/fpocket/blob/master/doc/GETTINGSTARTED.md) 目录或其中的 `pockets/`，用 `pocketN_atm.pdb` 或相应 CIF 文件找回残基。`read_pocket_residues` 读取包含 `chain_id, hetero_flag, residue_number, insertion_code` 的 TSV。`read_pocket_centers` 接收包含 `pocket_id, x, y, z, radius` 的 TSV。
- 原子坐标、几何量和残基组成直接来自结构。`get_residue_sasa` 使用完整模型的原子环境计算每个口袋残基的溶剂可及面积，单位为 Å²。相关功能使用现有的 Biopython、NumPy 和可选的 RDKit，不需要安装口袋预测或额外特征提取软件。

### 组装体与残基编号

结构筛选保留源文件校验和、模型 ID 和当前选中的构象。只筛选模型、链或完整残基时，原口袋仍可解析保留的残基。删原子或重编号时，新结构带有独立的残基坐标标识，需要在该结构上重新提取口袋。直接改变内存中的坐标或构象后也应重新提取，保存的接触距离反映提取时的几何。

默认结构操作选择传入结构中实际存在的首个模型。单个有文件模型号的模型写入 PDB 时保留 `MODEL` 记录。重新读取 PDB 或 mmCIF 时，Bio.PDB 内部模型 ID 按文件中的模型顺序重新分配。

`protein.read_biological_assembly(path, assembly_id="1")` 从 mmCIF 的组装体定义生成 Bio.PDB `Structure`，并返回生成链到源 label 链、作者链和操作序列的映射。组合操作从右向左应用。生成链 ID 可多于一个字符，导出组装体时使用 mmCIF。

`protein.read_residue_numbering(path, reference_sequences={"A": reference})` 返回作者完整残基键、模型文件号、mmCIF label 链和序列号、已观测序列下标、SIFTS UniProt 候选位置及参考序列比对状态。label 序列号与 UniProt 位置从 1 开始，已观测与参考序列下标从 0 开始。缺少坐标和缺少映射分别报告。等分比对若产生不同映射，标记为 `ambiguous_alignment`，达到比对枚举上限且结论未定则标记 `alignment_limit`。用 `pocket.get_residue_numbering(structure, site, numbering)` 可直接取回口袋残基在源文件中的记录，包括组装体复制出的链。

从库读取的文件提取口袋时，`Pocket` 自动保存源 SHA-256、组装体 ID 和当前构象选择规则。配体、中心或查询原子提取的口袋还保存每个入选残基的最短重原子距离。把口袋应用到重新读取的文件时会核对来源。直接传入外部构建的 Bio.PDB 对象时，文件来源可能为空。批量中心查询用 `pocket.extract_center_pockets`，配体和中心批量接口均支持 `backend="scan"`、`"kdtree"` 和默认的 `"auto"`。

## 小分子与反应组分

以下示例需要 `.[chem]`。

```python
from biocrate import molecule, reaction

assert molecule.canonicalize_smiles("OCC") == "CCO"
assert molecule.tanimoto_similarity("CCO", "OCC") == 1.0
inchi, key, formula, mass, charge = molecule.molecular_properties("CCO")

example = "O.CC>N>CCO"
assert reaction.get_reactants(example) == ["O", "CC"]
assert reaction.get_agents(example) == ["N"]
assert reaction.get_products(example) == ["CCO"]
assert reaction.largest_reactant(example) == "CC"
assert reaction.canonicalize_reaction(example, reverse=True) == "CCO>>CC.O"
assert reaction.bond_changes("[CH3:1][OH:2]>>[CH2:1]=[O:2]") == {(1, 2): (1.0, 2.0)}
```

- `mol_from_smiles` 返回 RDKit 分子。`morgan_fingerprint` 默认使用半径 2、2048 位和手性信息。`generate_conformer(smiles, num_conformers=20)` 生成多个候选，返回带一个选定构象的分子。

## 酶学与催化注释

`enzyme` 负责处理内存中的记录。下载数据用 `data`，解析已有 UniProtKB JSON 无需联网。

```python
from biocrate import enzyme

assert enzyme.extract_ec_numbers("LDH (EC 1.1.1.27)") == ["1.1.1.27"]
assert enzyme.parse_ec_number("3.5.1.n3") == (3, 5, 1, "n3")
assert enzyme.ec_prefix("1.1.1.27", level=3) == "1.1.1"
assert enzyme.ec_common_depth("1.1.1.27", "1.1.1.28") == 3
assert enzyme.identify_cofactors(["NADH", "pyruvate", "CHEBI:30616"]) == ["NADH", "CHEBI:30616"]

kcat = enzyme.convert_kcat(120, "min^-1")
km = enzyme.convert_concentration(1, "mM")
assert enzyme.catalytic_efficiency(kcat, km) == 2000
assert enzyme.michaelis_menten_rate(substrate=km, km=km, vmax=10) == 5
```

- `is_valid_ec_number` 和 `normalize_ec_number` 检查四级编号格式，不查询 EC 是否已获登记。缺失的尾部层级写成 `-`，解析为 `None`。临时编号保留 `n` 前缀。`ec_class_name` 返回一级类名，`ec_distance` 计算已知前缀间的树路径长度，不能据此判断化学相似度。
- `classify_cofactor`、`is_known_cofactor` 和 `identify_cofactors` 按常见缩写或指定 ChEBI ID 识别候选组分。词表见 [cofactor.py](src/biocrate/enzyme/cofactor.py)，参考 [Rhea 化合物表](https://ftp.expasy.org/databases/rhea/tsv/chebiId_name.tsv)。具体反应中的角色需要注释支持，程序不会自动删除 ATP、NADH 等组分。
- `convert_kcat` 支持 `s^-1`、`min^-1`、`h^-1`，默认输出每秒。浓度支持 `M`、`mM`、`uM`、`µM`、`μM`、`nM`、`pM`，默认输出 mol/L。`turnover_number(vmax, enzyme_concentration)` 要求浓度单位一致。上例的催化效率单位为 M⁻¹·s⁻¹。单底物速率公式要求底物浓度和 Km 同单位。
- `parse_enzyme_annotation(entry)` 汇总名称、序列、物种、EC、催化活动、位点、辅因子和 PDB ID。EC 汇总也包含别名、`includes` 和 `contains` 中的编号，保留含 `-` 的部分分类。`parse_catalytic_activities` 逐条保留反应式、EC、Rhea、ChEBI、证据和生理方向。`extract_reaction_ids` 只汇总主反应编号。`extract_catalytic_sites`、`extract_binding_sites` 和 `extract_cofactors` 返回原始条目，UniProt 位点沿用 **1 基闭区间**。

## 反应清洗与去重

`reaction.split_reaction`、`get_reactants`、`get_agents`、`get_products`、`reverse_reaction` 和 `remove_agents` 仅操作文本。化学检查、标准化及下列示例需要 RDKit。

```python
from biocrate import data, reaction

records = [
    ("a", "[CH3:1][OH:2]>>[CH2:1]=[O:2]"),
    ("b", "[OH:7][CH3:9]>>[O:7]=[CH2:9]"),
    ("c", "C=O>>CO"),
]
unique, id_map = data.deduplicate_reactions(records)
assert id_map == {"a": "a", "b": "a", "c": "c"}
assert unique["a"] == records[0][1]
assert reaction.are_equivalent(unique["a"], unique["c"], ignore_direction=True)
assert reaction.cancel_common_components("O.O.CC>N>CCO.O") == "CC.O>N>CCO"
assert reaction.is_balanced("CC(=O)O.CCO>>CC(=O)OCC.O")
assert reaction.element_balance("CCO>>CC=O") == {"H": -2}
```

| 操作 | 规则 |
| --- | --- |
| `split_reaction` | 按反应物、试剂、产物拆分。保留顺序和重复项。两端不能为空，内部不得含空白或空组分 |
| `is_valid_reaction` | 进一步用 RDKit 解析所有组分，合法性与配平、映射分别判断 |
| `canonicalize_reaction` | 两侧分别规范化并排序，保留映射和重复项。默认省略中间试剂，`include_agents=True` 保留试剂。非法输入抛出 `ValueError` |
| `reaction_key`、`are_equivalent`、`data.deduplicate_reactions` | 默认忽略映射编号和中间试剂，区分方向、立体构型及重复次数。可传 `ignore_atom_maps=False`、`include_agents=True` 或 `ignore_direction=True`。去重保留首条原始记录及 ID 对照表 |
| `cancel_common_components` | 按带映射的规范化结构逐份抵消，任一侧变空时抛错 |
| `balance_report` | 计算产物减反应物的元素数量和形式电荷差，忽略试剂，分别统计同位素。遇到通配原子，`is_balanced`、`element_balance` 和 `charge_balance` 返回 `None` |

比较键不自动合并不同质子化状态、互变异构体或显式氢写法。`isomeric=False` 同时省略立体和同位素信息。以上接口处理常规三段式反应 SMILES，不解析扩展 CXSMILES 或配位箭头。

## 原子映射与反应变化

```python
from biocrate import reaction

lactate = (
    "[CH3:1][C@H:2]([OH:3])[C:4](=[O:5])[O-:6]"
    ">>[CH3:1][C@@H:2]([OH:3])[C:4](=[O:5])[O-:6]"
)
reaction.validate_atom_maps(lactate)
assert reaction.bond_changes(lactate) == {}
assert reaction.reaction_center(lactate)["atom_maps"] == [2]
assert reaction.center_environment(lactate, radius=1) == [1, 2, 3, 4]
```

- `has_atom_maps` 判断是否存在编号。`get_atom_maps` 和 `unmapped_atoms` 用 0 基的（组分序号，原子序号）定位，保留显式 H。`atom_correspondence` 返回每个映射号在两侧的位置。`validate_atom_maps` 要求反应物和产物两侧映射完整、各侧唯一、对应元素和同位素一致。`renumber_atom_maps` 按首次出现顺序重编号，`remove_atom_maps` 清除编号。这些函数不推断缺失的原子对应关系。
- `reaction_center` 汇总成键、断键、键级变化以及电荷、氢数、自由基电子数和立体标记变化。`bond_changes`、`atom_changes`、`stereochemical_changes` 可单独调用。立体符号为按映射号排序后的相对方向，适用于四面体中心和双键，不能当作 CIP 标签或直接推断反应机制。`center_environment` 在两侧键的并集上按键数扩展。
- `parse_reaction_template` 解析反应 SMARTS 并保留查询约束。`extract_reaction_template` 从已映射反应提取局部片段 SMARTS。截断邻域可能丢失外围约束，使用前应检查所需的反应上下文。

## 数据库与本地文件

数据库操作统一从 `biocrate.data` 调用。以下示例需要联网，返回内容以数据库当前版本为准。

```python
from biocrate import data, enzyme

entry = data.fetch_uniprot_entry("P00338")
annotation = enzyme.parse_enzyme_annotation(entry)
for activity in annotation["catalytic_activities"]:
    print(activity["ec_number"], activity["rhea_ids"], activity["directions"])

record = data.fetch_rhea_reaction("RHEA:23444")
participants = data.parse_rhea_equation(record["equation"])
print(record["definition"], participants["arrow"])
```

| 数据源 | 常用入口与返回内容 |
| --- | --- |
| [UniProtKB](https://www.uniprot.org/) / UniParc | `fetch_uniprot_entry` 返回原始 JSON，`fetch_uniprot_info` 返回注释摘要，`fetch_uniprot_reactions` 返回催化活动，`fetch_uniprot_fasta` 返回 FASTA 文本。摘要和 `fetch_uniparc_info` 通过 `include_sequence=True` 加入序列 |
| [Rhea](https://ftp.expasy.org/databases/rhea/) | `fetch_rhea_reaction`、`fetch_rhea_participants`、`fetch_rhea_directions` 分别查询记录、两侧组分和四种方向编号。保留系数、成组的 ChEBI ID 及反应箭头 |
| [ChEBI](https://www.ebi.ac.uk/chebi/tools) / PubChem | `fetch_chebi_compound`、`fetch_chebi_smiles`、`fetch_pubchem_compound(cid)`、`fetch_iupac_name(smiles)` |
| RCSB / AlphaFold DB | `fetch_rcsb_ligand_info`、`fetch_rcsb_fasta`、`fetch_rcsb_chain_fasta(pdb_id, chain_id)`、`fetch_alphafold_predictions`。链 ID 使用作者编号。`download_rcsb_pdb`、`download_rcsb_cif` 写入当前目录 |
| [SCOPe](https://scop.berkeley.edu/help/api/ver=2.08) | `download_scope(pdb_id, release="2.08")` 从指定发布版的 PDB 快照下载完整坐标文件 |
| [PDBe SIFTS](https://www.ebi.ac.uk/pdbe/docs/sifts/) | `fetch_residue_mapping` 或 `read_residue_mapping(path)` 读取带 SIFTS 注释的 PDBe updated mmCIF，返回（文件模型号，作者链 ID，作者残基号，插入码）到（UniProt ID，1 基位置）的映射，仅包含有坐标且已映射的残基 |
| [M-CSA](https://www.ebi.ac.uk/thornton-srv/m-csa/download/) / InterPro / KEGG | `fetch_catalytic_residues(accession)` 返回人工注释的催化残基记录，`fetch_interpro_entries(accession)` 读取全部分页，`fetch_kegg_reaction("R00001")` 返回原始文本 |
| [BRENDA](https://www.brenda-enzymes.org/download.php) / SABIO-RK | `read_brenda_enzymes(path)` 读取用户下载并解包的 JSON 中的 `data` 字典。`iter_sabio_kinetics(path)` 逐行读取带表头的 TSV，保留原始单位和实验条件。两者支持 gzip |

**批量处理 Rhea** 时，单次在线查询会读取对应的整份发布文件。建议下载 [反应记录](https://ftp.expasy.org/databases/rhea/txt/rhea-reactions.txt.gz)、[方向表](https://ftp.expasy.org/databases/rhea/tsv/rhea-directions.tsv) 和 [反应 SMILES](https://ftp.expasy.org/databases/rhea/tsv/rhea-reaction-smiles.tsv) 后，把文件路径分别传给 `iter_rhea_reactions`、`iter_rhea_directions` 和 `iter_rhea_smiles`。省略路径时各迭代器读取一次官方发布文件。主反应编号与有向编号不同，关联时按方向表匹配，部分记录没有对应的 SMILES。

## 批量整理酶与反应数据

### 固定发布版与本地 SQLite 查询

使用 `data.iter_uniprot_batch(ids, cache_dir=cache, release="YYYY_NN")` 时，成功记录保存在指定发布版的子目录。每条记录包含发布版、UTC 下载时间和内容 SHA-256。已缓存的发布版可通过 `offline=True` 使用。在线缓存未命中时，只有服务器返回指定发布版才会接受其响应。无版本参数时仍可读取原有 JSON 缓存，旧记录的来源信息为空。保存分页游标时同时保存 `page["release"]`，续传时将它作为 `release=` 参数传回。迭代器会检查分页之间的发布版一致性。发布版本来自 [UniProt 响应头](https://www.uniprot.org/release-notes/)。

先调用 `data.read_rhea_release`，再把得到的快照传给 `data.write_rhea_database(path, snapshot)`，即可生成 SQLite 文件。`data.read_rhea_database_metadata` 返回发布版和输入校验和。`data.query_rhea_database` 支持 `rhea_id=`、`ec_number=`、`chebi_id=` 和 `accession=`，多个参数按交集筛选。查询以精确 Rhea ID 为单位，保留方向。只有关联记录的条目会保留 ID，反应正文为 `None`。

### 清洗序列、反应与表格

`sequence.normalize_sequence(text, molecule_type)` 去除空白、转为大写并校验字符。默认使用 DNA，RNA 传 `"RNA"`，蛋白质传 `"protein"`。前两者支持 IUPAC 模糊碱基，蛋白质限 20 种标准氨基酸。空序列或非法字符会报错。只需忽略空白与大小写并保留未知字符时，可继续使用 `data.deduplicate_sequences`。

下例把检查结果按输入顺序写成压缩 TSV。反应规范化需要 RDKit。

```python
from pathlib import Path
from tempfile import TemporaryDirectory

from biocrate import data, io, sequence

assert sequence.normalize_sequence("mk t\nV", "protein") == "MKTV"
records = [("r1", "CO>>C=O"), ("r2", "OC>>C=O"), ("r3", "CC>>")]
with TemporaryDirectory() as folder:
    report = Path(folder) / "audit.tsv.gz"
    columns = ["row", "id", "smiles", "key", "representative", "status", "error"]
    io.write_tsv(report, data.iter_reaction_audit(records), columns=columns)
    rows = list(io.iter_tsv(report))
    assert [row["status"] for row in rows] == ["ok", "duplicate_reaction", "invalid_reaction"]
    assert rows[1]["representative"] == "r1"
```

- `iter_reaction_audit` 的行号从 1 开始。空白或非字符串 ID 记为 `invalid_id`，重复 ID 记为 `duplicate_id`。首次出现的有效 ID 会占用该编号，即使对应反应非法。规范化规则与 `reaction_key` 一致，传 `ignore_direction=True` 可合并反向反应。内存随不同 ID 和反应键数量增长。
- `io.iter_csv` 和 `io.iter_tsv` 按表头返回字符串字典，保留前导零，支持引号、跨行字段和 UTF-8 BOM。空列名、重复列名或行宽不一致会报错。`write_csv` 和 `write_tsv` 要求显式指定 `columns`，全部写完后才替换目标文件。支持 `.gz`。表格中的 `None` 写为空字段，需要区分空字符串与空值时使用 JSONL。

### 从本地注释建立配对

`data.iter_uniprot_entries(path)` 读取 UniProtKB JSON 单条记录、数组或含 `results` 的搜索结果页。大批量数据建议使用每行一条记录的 `.jsonl` 或 `.jsonl.gz`，可以逐行处理。把记录传给 `iter_uniprot_reactions` 可按催化活动展开，保留证据和方向，包括缺少 Rhea 编号的活动。`build_enzyme_reaction_pairs` 只保留能对应主反应编号的唯一配对。

```python
from biocrate import data

entries = [{
    "primaryAccession": "P00338",
    "comments": [{"commentType": "CATALYTIC ACTIVITY", "reaction": {
        "reactionCrossReferences": [{"database": "Rhea", "id": "RHEA:23444"}]
    }}],
}]
pairs = data.build_enzyme_reaction_pairs(entries)
assert pairs == [("P00338", "RHEA:23444")]
assert data.group_by_enzyme(pairs)["P00338"] == {"RHEA:23444"}
assert data.group_by_reaction(pairs)["RHEA:23444"] == {"P00338"}
```

也可以直接用 [Rhea 的 TSV 发布文件](https://ftp.expasy.org/databases/rhea/tsv/)。以下示例假设两个文件已放在当前目录。

```python
from biocrate import data, io

rows = data.iter_rhea_enzyme_reactions("rhea2uniprot_sprot.tsv", "rhea-reaction-smiles.tsv")
io.write_tsv("enzyme_reactions.tsv.gz", rows,
             columns=["accession", "master_id", "rhea_id", "direction", "smiles"])
```

- 关联时只在内存中建立 SMILES 索引，按 UniProt 对照表的行序输出全部记录。用 `rhea_id` 精确匹配，缺失时保留 `None`。同一编号出现冲突 SMILES 会报错。不会根据主反应编号猜测方向。
- `UN` 表示方向未指定，`LR` 和 `RL` 分别表示从左到右和从右到左，`BI` 表示双向。若研究对象是酶与主反应的关系，可对 `(accession, master_id)` 去重。仅筛选有 SMILES 的行会遗漏部分关联。
- `iter_rhea_cross_references(path)` 读取含 `RHEA_ID / DIRECTION / MASTER_ID / ID` 四列的 Rhea 对照表，最后一列返回为 `external_id`。适用于 UniProt 和 EC 文件。`iter_rhea_chebi_smiles(path)` 读取无表头的 `rhea-chebi-smiles.tsv`，返回 ChEBI 编号和分子 SMILES。以上本地文件均可使用 gzip。

### 配对去重、分组与重叠检查

```python
from biocrate import data

pairs = [("E1", "R1"), ("E1", "R2"), ("E2", "R2"), ("E3", "R3"), ("E3", "R3")]
unique = data.deduplicate_pairs(pairs)
assert len(unique) == 4
left, right = data.split_double_cold(pairs, test_fraction=0.5, seed=42)
overlap = data.pair_overlap([pairs[i] for i in left], [pairs[i] for i in right])
assert overlap == {"enzymes": set(), "reactions": set(), "pairs": set()}
```

`deduplicate_pairs` 按首次出现顺序去重。可通过 `enzyme_ids`、`reaction_ids` 传入原始 ID 到代表 ID 的映射，再合并配对。传入的映射必须覆盖相应列。

`split_double_cold` 将直接或间接共享酶或反应的记录划入同一连通分量，保留所有重复行和原始 0 基行号。`test_fraction` 按分量数计算，实际行数比例可能偏离目标。只有一个连通分量时函数会报错。需要隔离同源簇时，先将每行 ID 换成相应簇 ID，保持行数与行序不变。仅需隔离单列时使用 `group_split`。

`split_double_cold`、`split_double_cold_three_way` 和 `audit_pair_split` 均可传 `sequences={酶ID: 序列}`。此时先去空白、转大写，将完全相同的序列归并，再按代表 ID 划分或检查。报告中的酶 ID 为代表 ID，行号仍对应输入。未传时按原 ID 处理。

### 双冷切分报告和 Rhea 版本比较

`data.split_double_cold_three_way(pairs, validation_fraction=0.1, test_fraction=0.1)` 返回集合行号和审查报告。算法按输入行数逼近目标，始终把每个酶–反应连通分量完整放入一个集合。报告包含实际比例、各集合行数、最大分量、漏分行和跨集合的酶或反应 ID。`data.audit_pair_split` 可检查已有划分。若要按同源簇或反应簇隔离，可先把两侧 ID 映射成相应簇 ID。

`data.read_rhea_release(release, reactions_path, directions_path, smiles_path=..., uniprot_path=...)` 保存本地导出的版本标签、文件名和实际 SHA-256。`data.compare_rhea_releases(before, after)` 比较使用相同类型导出的两个快照，列出新增、移除和变更的反应、方向和 SMILES，以及增减的定向 UniProt 关联。快照可以写入 JSON 保存。版本标签由调用者提供。

### 其他数据整理接口

| 模块 | 常用操作 |
| --- | --- |
| `sequence` | `clean_sequence` 返回清理后的序列和原字符串偏移，`ambiguous_positions` 返回清理后序列的模糊字符位置。`extract_interval` 采用 0 基左闭右开坐标，支持正负链。`parse_substitution`、`apply_substitutions` 和 `sequence_substitutions` 用 1 基替换记法。应用前检查参考残基和同位点冲突。 |
| `sequence.qc` | `iter_paired_fastq` 检查双端读段数和名称。`trim_read` 同步裁切序列与质量。`filter_fastq` 过滤单个 FASTQ，返回保留和丢弃计数。 |
| `molecule` | `iter_smiles_audit` 保留原行号和失败原因，报告规范 SMILES、InChIKey 和片段数。`fragment_smiles` 显式拆分连接组分。 |
| `reaction` | `inspect_reaction` 分别检查文本格式、RDKit 结构、原子映射、元素和电荷守恒。`replace_reaction_components` 替换指定反应侧并保留顺序和重复组分。 |
| `enzyme` | `filter_catalytic_activities` 按每条活动的证据代码筛选。`normalize_kinetic_measurement` 支持 kcat、Km、Ki 的数值、范围及比较符，保留原始条件。 |
| `data` | `parse_uniprot_header` 解析 UniProtKB FASTA 标题。`iter_uniprot_batch` 按 accession 处理 HTTP 结果，可把成功记录缓存到本地。`iter_uniprot_pages` 返回查询结果、发布版本和可保存的续传 URL，参见 [UniProt 分页文档](https://www.uniprot.org/help/pagination)。`build_rhea_index` 从本地同一发布版的反应、方向和可选 SMILES 文件构建 Rhea、EC 和 ChEBI 索引。 |
| `data` | `audit_join` 报告关联基数、重复键、缺失键及未匹配行。`profile_table` 统计空值和唯一值。`split_groups_three_way` 返回按组隔离的训练、验证、测试原行号。`iter_batches` 和 `write_jsonl_shards` 用于有界分批。 |

## 评价指标

```python
from biocrate import metrics

scores = metrics.evaluate_retrieval([[1, 0, 1]], [[0.9, 0.8, 0.7]], k=1)
assert scores["hit_rate@1"] == 1.0
assert scores["recall@1"] == 0.5
```

- 分类和回归指标拒绝空数组及非有限数值。二分类要求标签为 0 或 1。ROC 和 PR 曲线合并同分阈值，`pr_auc_score` 使用梯形积分。F1 仅在自身分母为 0 时使用 `zero_division`。MAPE 的 `epsilon` 必须是有限正数。
- 检索矩阵按查询 × 候选排列，每行至少一个正例。同分按原列顺序。Hit Rate 统计前 k 项有命中的查询比例，Recall 先计算每行正例召回比例再平均。MRR、MAP 使用完整排序，各查询等权。

## C 加速与测试

安装时若有可用的编译器和 Python 开发头文件，构建过程会尝试编译 `biocrate._native._C`。
无扩展时使用相同的公开接口和 Python 回退实现，无需安装 orjson。

- C 读取器处理常见 UTF-8 JSON 和 JSONL 记录，缓存文档内重复出现的短键。含转义字符串、嵌套过深或数字过长的文档或单行交给标准库解码。
- 对于 k ≤ 10 且计数表大小不超过输入碱基数 16 倍的 DNA 序列，使用双比特滚动计数。其他情况使用 Python。
- 普通 ASCII 反应 SMILES 由 C 拆分，特殊字符和无效格式交由 Python 统一处理。此加速只覆盖文本拆分，化学检查由 RDKit 执行。
- `_native/processing.c` 加速序列清洗与字符检查、FASTQ 质量分数累计、常见 ChEBI 反应式和四列 Rhea 关联表的解析。成组的 ChEBI ID、符号系数等特殊写法交给 Python 处理。
- `_native/structure.c` 加速普通 mmCIF 分词和 PDB 固定列字段转换，最终构建标准 Bio.PDB 对象。PDB 中的 `ANISOU`、`SIGATM`、`SIGUIJ` 和不满足快速路径的记录使用 Biopython 原解析器。mmCIF 的 Unicode 等特殊输入使用 Biopython 原分词。mmCIF 读取保留 Bio.PDB 的头信息。
- `_native/text.c` 加速常见 FASTA 序列块及字节偏移建索引、保留位置的序列清洗、四行 FASTQ 解析和无引号的 ASCII TSV。Unicode、折行 FASTQ、异常记录和超长输入可走原有解析路径。
- `_native/structure.c` 支持 mmCIF 按需解析残基编号和 SIFTS 所需字段。`_native/components.c` 在保持原行序和连通分量定义的前提下加速双冷切分。
- `_native/spatial.c` 计算批量最近距离，口袋提取时每个模型的坐标只整理一次。整体耗时仍受结构遍历、原子数和配体数影响。
- `bench_structure.py` 先比较两条路径的结构、读写结果与距离计算，再交替计时。结构速度取决于文件内容、格式和异常记录。不支持原生快速路径的 PDB 会回退。
- 基准脚本先校验两种路径的结果，再交替测量 7 轮。样本为 5 万条 JSON/JSONL 记录、6 万条反应 SMILES 与 50 万个合成 DNA 碱基。

```bash
python -c "import biocrate; print(biocrate.HAS_C)"
python -m pytest -q
python benchmarks/bench_native.py
python benchmarks/bench_processing.py
python benchmarks/bench_structure.py path/to/structure.cif path/to/structure.pdb
# 可加 --tsv path/to/table.tsv 和 --reaction-smiles path/to/rhea-reaction-smiles.tsv
```

`bench_processing.py` 默认使用合成样本。运行 `python benchmarks/bench_processing.py path/to/rhea` 可用本地 `rhea-reactions.txt.gz` 和 `rhea2uniprot_sprot.tsv` 复测。反应式计时只含已读入内存的方程解析，TSV 和 FASTQ 计时包含文件读取。蛋白质与 FASTQ 使用固定的合成样本。

序列功能也可单独用 `python -m unittest discover -s tests -p test_sequences.py -v` 测试。
相关实现可参考 [Biopython SeqUtils](https://github.com/biopython/biopython/blob/master/Bio/SeqUtils/__init__.py) 和 [PairwiseAligner 文档](https://biopython.org/docs/latest/api/Bio.Align.html)。


GitHub Actions 的 wheel 测试覆盖 Windows 和 Ubuntu、Python 3.10 和 3.13、原生和纯 Python 两种安装方式。最低支持环境固定 Biopython 1.81。它从源码包构建 wheel，然后在源码目录之外安装和运行测试。本地通过 `BIOCRATE_BUILD_NATIVE=0` 可显式构建纯 Python wheel。

### 批量口袋搜索基准

安装的 wheel 包含 `py.typed`。公开的 `Pocket`、`ResidueNumbering` 和 `PairSplitReport` 可直接用于下游标注。CI 会从源码目录之外对安装好的 wheel 运行 `tests/typing_contract.py` 的 mypy 检查。

用 `python benchmarks/bench_pocket_search.py path/to/structure.cif` 比较已加载结构上的完整口袋提取。脚本先检查两条路径的残基集合和距离，再交替计时。Windows CPython 3.12 上，4HHB 的 4,779 个原子以 4.5 Å 搜索 1、128 和 1,024 个中心时，线性扫描耗时 4.39、27.48 和 197.56 ms，KD-tree 耗时 11.70、22.46 和 104.28 ms。自动模式只在批次规模足够大且半径较小时建树。

### 0.1.0 发布验证

用 `python tests/check_public_api.py` 运行测试并核对公开函数调用。完整审计环境需要 `.[all,parquet,dev]`。联网适配器的测试使用固定的响应样例，README 中依赖公开数据库的示例可另行联网验证。构建产物可用 `python -m twine check --strict dist/*` 检查版本元数据和 README 渲染。

### 0.1.0 新增加速基准

`python benchmarks/bench_release.py` 测试 FASTA 建索引及保留原始偏移的序列清洗。可通过 `--fastq`、`--sifts`、`--rhea-crossrefs`、`--pocket-structure` 提供本地文件，复测其余四项。每组先比对输出再计时。

| 工作量 | 原路径 | 新路径 | 加速 |
| --- | ---: | ---: | ---: |
| 10 万条 FASTA 建索引，含 SHA-256 | 1,858.64 ms | 177.48 ms | 10.47× |
| 5,000 条合成序列清洗并保留原始字符下标 | 1,088.09 ms | 85.20 ms | 12.77× |
| 25,000 条 FASTQ 的完整质量统计 | 143.73 ms | 36.03 ms | 3.99× |
| 1TIM mmCIF 读取 SIFTS 所需列 | 73.13 ms | 6.04 ms | 12.11× |
| 404,521 条真实配对的完整三路双冷切分 | 1,208.88 ms | 698.56 ms | 1.73× |
| 4HHB 同一模型的 4 个口袋 SASA | 5,826.62 ms | 1,449.27 ms | 4.02× |

结果来自 Windows CPython 3.12，使用相同文件和输入。SIFTS 行比较的是按需列解析与已有的原生分词加全列解析，完整结构读取仍走完整解析路径。SASA 用 `pocket.get_residue_sasa_many` 复用每个模型的 Biopython 计算。

### 本机基准记录

Windows x64、CPython 3.12.7、Biopython 1.87。比较同一输入的两条路径，各跑 7 轮，表中为耗时中位数。`PDB` 与 `mmCIF` 计入文件读取及 Bio.PDB 对象构建，其他结果按表中的工作量计时。

| 工作量 | Python 回退 | C 路径 | 加速 |
| --- | ---: | ---: | ---: |
| PDBe 1TIM mmCIF，3,740 个原子 | 323.38 ms | 126.02 ms | 2.57× |
| AlphaFold P53554 / P20853 PDB，各约 3,000–4,000 个原子 | 41.44 / 48.01 ms | 28.49 / 33.07 ms | 约 1.45× |
| 30,000 个原子到 24 个查询点的最近距离 | 12.28 ms | 2.15 ms | 5.71× |
| 5,000 条 1,000 碱基序列统计 | 376.90 ms | 40.09 ms | 9.40× |
| 20,000 条 1,000 碱基 FASTA，普通文件 / gzip | 127.24 / 114.64 ms | 51.11 / 71.03 ms | 2.49× / 1.61× |
| 404,521 条 UniProt–Rhea 关联 TSV | 741.15 ms | 432.63 ms | 1.71× |

另外，584 条 Rhea 反应的批量比较键通过缓存重复的 RDKit 规范组分，由 1,154.50 ms 降到 568.51 ms，约 2.03×。口袋行计量的是距离计算，整个口袋流程还有解析和遍历成本。
