# 本次修订记录

## 修订基准

以历史原始脚本、`02_check_517_to_515.sh`、`03_WGCNA_515_to_37.R`、`WGCNA_515_to_163.R`、`WGCNA_163_to_37.R`、`solanum_transcriptome_analysis.R`、`rebuild_genome_sequencing_all_region_v2.py`以及既有37基因列表为核对依据。

## 核心修订

1. **1217时序候选**：使用`rowSums(counts)>20`、`padj<0.05`、`|log2FC|>0.5`，集合定义为`(40DPA∩55DPA)-(0DPA∪25DPA)`；VST采用历史`blind=TRUE`。
2. **WGS历史变异规则**：只比较BIG与SN-14的0/0、1/1相反纯合；跳过多ALT记录；保留HIGH/MODERATE；ANN第5项读取GeneID。不额外要求SN-17和A6n同时呈相反纯合。
3. **517→515**：将`Snigrum_NLR_00G000850`和`Snigrum_NLR_00G015550`写入固定历史排除名单。517原始集合完整保存，正式515集合单独生成。排除不再依赖GTF解析结果。
4. **515→494**：从StringTie merged GTF建立网络ID与Snigrum ID映射；对同一Snigrum ID对应多个网络ID的情况，按旧版`match()`在排序映射表中取首个的行为复现，并输出歧义审计表；一个网络ID对应多个参考基因则停止。
5. **494→163**：使用32个模块与3个性状的96次Pearson检验，对全部P值统一BH校正，FDR<0.05筛选显著模块。
6. **163→37**：保留`|MM|>=0.80`和`GSmax>=0.60`双阈值；加入历史37个GeneID集合校验。
7. **总控与工程化**：增加配置化路径、输入预检、工具/包检查、分模块日志、`FORCE_REBUILD=1`、严格数量核验与运行清单。

## 已执行测试

- `bash -n`：所有shell脚本语法检查通过。
- `python3 -m py_compile`：全部Python脚本语法检查通过。
- `tests/smoke_test.sh`：合成VCF测试BIG/SN-14相反纯合、FORMAT中GT不在首位、多ALT排除及ANN GeneID提取；合成整合数据测试两个NLR排除与517→515逻辑；合成GTF测试transcript_id在gene_id前时仍能正确映射；全部通过。
- 历史37基因参考名单：37行、无重复。

## 尚未完成的真实数据验证

本次运行容器没有用户服务器上的原始FASTQ、原始VCF、参考基因组、GTF、果实性状表及R/WGCNA环境。因此没有在真实测序数据上执行完整流程，也不能声称已经实际重新生成历史37个基因。交付版默认严格模式会在真实服务器逐节点检查1217、56497、517、515、68277、32、494、13、163和37；最终37个ID必须与历史参考名单完全一致。若不一致，程序停止并报告差异，不会手动补齐。
