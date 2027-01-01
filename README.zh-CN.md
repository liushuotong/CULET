# CULET 中文说明

CULET 是由 [DIAMOND 2.2.8，build 188](https://github.com/bbuchfink/diamond/tree/v2.2.8) 修改而来的独立分支。CULET 贡献者于 2027 年 1 月 1 日和 2 日修改。按 [GPL-3.0-or-later](LICENSE) 分发。原作者、第三方许可和修改内容见[声明](NOTICE.md)及[逐文件清单](docs/CHANGES.md)。

## 两种搜索模式

目标库都是蛋白质。蛋白质查询用 blastp，核酸查询用 blastx。后者先按遗传密码表翻译，再在氨基酸层面比对。

|模式|用法|适用范围|
|---|---|---|
|常规|省略 `--remote`|延续 DIAMOND 原有搜索流程，保留灵敏度、输出和过滤参数。|
|远缘|加 `--remote`|用三组短种子搜索远缘同源。候选、排名和输出可能变化。|

旧脚本中的 `--remote-fast` 请改成 `--remote` 。之前用 `--remote` 的脚本现在会使用原快档算法。原七组种子的远缘算法已移除。历史数据里的 F 和 R 分别指原快档和已移除的旧远缘档。

## 编译与检查

需要 CMake 3.16 或以上版本、支持 C++17 的编译器、线程库、SQLite3 和 zlib 开发文件。以下命令从项目根目录执行。CMake 3.20 之前请在 build 目录内运行 ctest。

~~~sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DCULET_WITH_CUDA=OFF
cmake --build build --parallel 8
ctest --test-dir build --output-on-failure
python3 tools/smoke.py --culet build/culet
~~~

## 建库和搜索

~~~sh
./build/culet makedb --in proteins.faa -d proteins
./build/culet blastp -q queries.faa -d proteins.dmnd -p 8 -o hits.tsv
./build/culet blastp --remote -q queries.faa -d proteins.dmnd -p 8 -o remote.tsv
./build/culet blastx -q reads.fna -d proteins.dmnd -p 8 -o translated.tsv
./build/culet blastx --remote -q reads.fna -d proteins.dmnd -p 8 -o translated-remote.tsv
~~~

常规模式保留 DIAMOND 的灵敏度选项。远缘模式使用 BLOSUM62，不能叠加其他灵敏度、迭代或自定义种子策略。兼容性、位图和压缩开关见[参数手册](docs/CLI.md)。需要对照相同结果时，保持输入、数据库顺序、分块、线程数、打分及输出选项一致。

## 验证范围

本次 Linux CPU 版通过 42 项 CTest 和 34 项小规模功能检查。SCOPe 上常规输出与原版默认一致，远缘输出与旧快档一致。blastx 远缘模式检查了六个阅读框、正反链、移码和长读长选项。尚未评估其在真实核酸大样本上的灵敏度与速度。GPU 路径未验证。

[基准结果及限制](benchmarks/README.md) · [全部参数](docs/cli/options.tsv) · [输出字段](docs/cli/fields.tsv) · [验证记录](docs/validation/results.json)
