# 二阶算术加良序公理后的矩阵定位

两篇研究稿分别讨论给全二阶算术和 Π¹₁-CA₀ 加上一条良序公理后，怎样用具体矩阵表示所得理论的证明论序数。矩阵的秩一律取严格前驱的序型。

**两项等式都是纸面论证，尚未用 Lean 形式化。** 文末的程序可复算有限展开样本。

## Z₂ + WO(SHO)

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="equations/z2-dark.svg">
    <img alt="Z₂ + WO(SHO) 的候选序数为 D 下标小于 ω 的全有限行构造，等于 BTBMS 式 (0)(1^(2))(1,1)(3^(4)) 的严格初段秩" src="equations/z2-light.svg">
  </picture>
</p>

SHO 取所有有限行标准 BM4 的递归呈示 B<sub>&lt;ω</sub> 的序型。带标记构造的各个高度共用这个系数序。普通 BTBMS 的候选点按父列编号写作 **`(0)(1^(2))(1,1)(3^(4))`**。

从 `family(4)` 的起始式 `(0)(1^(2^(3)))` 出发，依次展开 `[1,1,1,1,1,1,2,0,1,2,1]` 即到达该点。文章研究该点以下的局部闭包。

[有限高度与全二阶算术](BMS-WO.md#full) · [标准路径、森林分解与两向比较](BTBMS-Z2-WO.md) · [btbm-lngi 固定版本](https://github.com/0i00000000a7/btbm-lngi/tree/4cb9d25eab1019a7c22a387dbabb983135ae29ed)

## Π¹₁-CA₀ + WO(BO)

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="equations/pi11-dark.svg">
    <img alt="Π¹₁-CA₀ + WO(BO) 的候选序数为 D₂(B₂)，等于 BM4 式 (000)(111)(110)(221) 的严格初段秩" src="equations/pi11-light.svg">
  </picture>
</p>

BO 取至多两行的标准 BM4 的递归呈示 B₂ 的序型。文中先给出[带标记的构造](BMS-WO.md#generation) D₂(B₂)，再与[普通三行 BM4 标准式](BMS-WO.md#cut) **`(000)(111)(110)(221)`** 比较。

## 需要进一步核对的步骤

两篇研究稿新增的开放森林反射、跨根合并、程序赋秩与保留区间的复制仍需核对。尤其是[矩阵记号一文第 5.1 节](BMS-WO.md#cut)对新块头的描述，按活动行理解会影响父列判断，正文保留了原句及具体样本。

## 复算有限样本

在仓库根运行以下命令即可。需要 Python 3.10 或以上，仅使用标准库。脚本保留断言，并运行文中的 `generate` 示例。

```sh
sh check.sh
```

| 程序 | 核对内容 | 复算记录 |
|---|---|---|
| [marked_bms.py](marked_bms.py) | 带标记展开与普通展开 | 42,312 个不同的词，49,976 个标记步，68,982 个普通步 |
| [check_cut.py](check_cut.py) | 普通三行 BM4 的路径、分配和降界 | 30,000 个压缩森林步，205 次对角形分配，1,025 次连续调用，另有非对角形样本 |
| [check_btbms.py](check_btbms.py) | BTBMS 局部指针与森林移动 | 24,000 次移动，其中 1,485 次旗展开、4,872 次越界复制，另有 240 次降界调用 |

## 用 Rust 交叉核对

按[第二篇第 5 节](BTBMS-Z2-WO.md)取固定源码，也可直接使用已有的同版源码。把五个文件的 SHA-256 与[清单](rust.sha256)核对后，在仓库根把 `src` 设为该仓库的 `src/rust` 目录并运行

```sh
(cd "$src" && sha256sum -c -) < rust.sha256
sh check.sh "$src"
```

这一步另需 `rustc`，无需 Cargo。脚本在临时目录中编译五个模块，检查写定的起始式经上述 11 步到达目标，再用 `fs::expand` 和 `compare::compare` 复核 67,105 个去重步骤。有限样本用于检验展开器和论证中的具体操作。无限情形的依据见各文相应章节。

复算使用 Python 3.14.10。Rust 1.86.0 与 1.99.1 两次交叉核对均通过。`height.rs` 第 3 行对 `Entry` 的导入未使用，Rust 编译时会给出一条警告。五个上游文件均按原样使用。
