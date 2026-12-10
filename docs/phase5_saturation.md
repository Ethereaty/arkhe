# 阶段 5 COI 替换饱和度人工流程

## 位置与默认值

默认不进行。启用后固定位置为：

```text
COI 密码子安全比对
→ ClipKIT codon 修剪
→ COI123 / COI12 / COI3
→ DAMBE/Xia 结果录入
→ 研究者选择数据集
→ 拼接
```

TreeWeaver 不自动控制 DAMBE GUI。它生成输入和说明，进入 `WAITING_FOR_SATURATION_RESULT`，等待用户返回录入或导入结果。

## 必填记录

COI123、COI12、COI3 各自记录：

- sequence count；
- Iss；
- Iss.cSym 与 pSym；
- Iss.cAsym 与 pAsym。

输出为：

```text
saturation_record.json
saturation_record.tsv
saturation_interpretation.md
```

## 解释

- Iss 同时显著低于适用的对称与非对称临界值：记录为 `NOT_SATURATED`。
- Iss 达到/高于临界值，或“不显著低于”的条件在两种树形下都成立：记录为 `SATURATION_RISK`。
- 两种树形结论冲突、p 值不清楚或序列少于 4：记录为 `UNCERTAIN`。

建议：

- COI3 清楚未显示严重饱和：建议 `COI123`。
- COI3 有风险而 COI12 正常：建议考虑 `COI12`。
- 结论冲突或不确定：建议分别分析两套或暂停人工判断。

## 决策边界

程序只给建议。用户必须明确选择：

1. `COI123`；
2. `COI12`；
3. 两套独立 prepared dataset；
4. 停止。

两套数据不得进入同一个下游 run。所有输出明确记录 `automatic_third_position_deletion=false`；TreeWeaver 不会根据饱和度结果自动删除第三密码子位点。
> TreeWeaver was renamed to ARKHE after Phase 5. Historical names and paths below are retained for provenance.
