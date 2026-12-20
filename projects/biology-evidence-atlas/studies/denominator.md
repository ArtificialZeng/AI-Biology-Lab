# 强刺激下的错误起步与纠正

[返回成果表](../README.md)　·　Codex　·　**B**

186 只小鼠、417,764 条可比试次中，强刺激下先转错的概率更低。只看先转错者会高估总体纠正收益。

## 证据边界

两个项目的条件答对率提高 24.31 和 16.50 个百分点。按全部试次计算，先错后对反而变化 −0.16 和 −0.90 个百分点。原联合预测失败，另一任务只支持错误起步减少。

## 公开来源

- [elifesciences.org · 63711](https://elifesciences.org/articles/63711)
- [academic.oup.com · 8155299](https://academic.oup.com/biostatistics/article/26/1/kxaf011/8155299)
- [GitHub · blocks.py](https://github.com/int-brain-lab/iblrig/blob/0ee17a14633f0dc7b87f268f433a027e73fd6d57/iblrig/blocks.py#L40-L45)
- [GitHub · trial_params.py](https://github.com/int-brain-lab/iblrig/blob/0ee17a14633f0dc7b87f268f433a027e73fd6d57/tasks/_iblrig_tasks_biasedChoiceWorld/trial_params.py#L162-L193)
- [biorxiv.org · 2026.07.26.740810v1.full](https://www.biorxiv.org/content/10.64898/2026.07.26.740810v1.full)
- [pmc.ncbi.nlm.nih.gov · PMC6913580](https://pmc.ncbi.nlm.nih.gov/articles/PMC6913580/)

## 可下载数据

[W1.csv](../data/mouse/W1.csv) · [W2.csv](../data/mouse/W2.csv) · [W3_primary.csv](../data/mouse/W3_primary.csv) · [W3_denominator.csv](../data/mouse/W3_denominator.csv) · [W3_bounds.csv](../data/mouse/W3_bounds.csv) · [W4_composition.csv](../data/mouse/W4_composition.csv) · [W4_transfer.csv](../data/mouse/W4_transfer.csv) · [W_verified.csv](../data/mouse/W_verified.csv)

## Codex · 先转错方向再答对，到底有没有变多？

| 观察量 | 原项目，弱 → 强 | 关联项目，弱 → 强 |
|---|---:|---:|
| 先反向起步 | 22.08% → 12.43% | 19.34% → 11.90% |
| 先反向起步且最终答对 | 7.28% → 7.12% | 7.44% → 6.54% |
| 反向起步中最终答对 | 32.98% → 57.29% | 38.50% → 55.00% |
| 所有试次答对 | 77.18% → 91.59% | 79.69% → 90.63% |

| 强刺激，两种目标侧都满足的比例下界估计 | 原项目 | 关联项目 |
|---|---:|---:|
| 程序触发后 100 毫秒内一直未越过两度 | 70.40% [66.89, 73.90] | 69.78% [65.50, 74.05] |
| 同一段时间轮位原始读数始终未变 | 32.31% [26.53, 38.08] | 21.54% [15.45, 27.63] |
| 从触发直到实际显示后 100 毫秒都未越过两度 | 42.17% [32.48, 51.86] | 54.00% [45.02, 62.98] |
| 从触发直到实际显示后 100 毫秒读数始终未变 | 0%，没有正下界 | 0%，没有正下界 |

| 100% 刺激减较低强度，百分点 | 估计与 99% 区间 | 事先裁定 |
|---|---:|---|
| 先反向越过两度 | −3.98 [−6.30, −1.67] | 通过 |
| 已反向的试次中最终答对 | +16.17 [−10.11, +42.45] | 未通过 |
| 全部试次中先反向且答对 | −1.29 [−3.78, +1.20] | 上界超过预定的 +1 点，未通过 |
