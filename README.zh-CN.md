# MutTile · 多模型同位点密度比较

在一个 ChimeraX 窗口内，对选中的结构并排查看同一位点的局部模型和密度。局部密度以 60% 透明的表面显示，沿用各自源图的等值面阈值和颜色。目标残基以不透明的彩色球棍突出。局部片段两端不显示跨断点的虚线，氢键和接触线仍可单独开启。已在 macOS 的 UCSF ChimeraX 1.11.1 和 1.12 中验证。Windows 和 Linux 尚未实测。

[English guide](README.md)

## 开发与维护

本插件主要由 Codex 开发。维护者个人精力有限，如遇 Bug，欢迎自行修复，也可以提交拉取请求（PR），让其他用户也能用上你的修复。

## 图形界面

1. 在 ChimeraX 中打开要比较的结构和各自的 MRC、CCP4 等密度图。先确认每张图和它配对的结构已经贴合。MutTile 对齐的是不同结构，不能替代模型与 map 的拟合。
2. 选择 **Tools → General → MutTile** 打开面板。也可使用 Tools → Volume Data → MutTile 或命令 `ui tool show MutTile`。勾选结构，在右侧逐行选择对应 map，选定参考模型。
3. 输入参考位点，如 `/A:120`，点击「添加位点」，再点击「应用比较」。普通旋转和缩放作用于所有格子。图中标出源模型编号、实际残基和 map 编号。详细映射见 Log。
4. 可一次录入 `/A:120,/A:145B`。用上一处、下一处切换，也可勾选「展示列表中全部位点」。同时勾选「平铺」并录入多个位点时，每行是一个模型，每列是一个参考位点。4 个模型和 2 个位点显示为 4 行 × 2 列，8 格各自以对应残基为中心同步旋转、放大。缺失位点会留空并标记，后面的位点仍在原列。修改残基半径、每端延伸数、密度范围、对齐、平铺或接触选项后点击「应用比较」。新增或关闭源模型后点「刷新模型」。
5. 结束时点击「还原原场景」。原模型、原图以及先前隐藏的模型保留原状态。若要保存当前对照图，可在比较中使用 ChimeraX 的图片导出。保存 .cxs 会先退出比较，写入原场景。

## 命令

假设 WT 为 #1、其 map 为 #2，突变体为 #3、其 map 为 #4。

```text
muttile models #1,3 ref #1 maps #1=#2,#3=#4 site /A:120 radius 4 flank 3 mapRange 2.5
muttile models #1,3 ref #1 maps #1=#2,#3=#4 site /A:120,/A:145
muttile next
muttile prev
muttile models #1,3 ref #1 maps #1=#2,#3=#4 site /A:120,/A:145 mode all
muttile reset
muttile clear
```

| 参数 | 行为 |
|---|---|
| models | 默认当前所有原始原子模型。指定子集时只处理所选结构。 |
| maps | 每个结构一项 `#结构ID=#mapID`，可共享 map，支持 `#5.1` 等层级 ID。 |
| ref | 默认所选模型中编号最小者。 |
| site | 参考模型的链和编号，可含插入码。支持逗号分隔多个位点。 |
| radius | 默认为 4 Å。只要某个氨基酸有一个原子落入目标残基任一原子的邻域，就纳入整个氨基酸。空间邻近的其他链也参与选择。 |
| flank | 每段选中的肽链向 N 端、C 端各延伸 3 个残基。沿同一条链计数，包含插入码，遇链端或主链断点停止。设为 0 可关闭延伸。 |
| mapRange | 默认保留距最终所选全部原子 2.5 Å 内的源图体素，范围外置零。 |
| align / tile | 均默认 true。已自行对齐可用 `align false`；`tile false` 在共同的参考坐标中叠加各组。 |
| mode | current 聚焦一处。all 配合 tile true 为每个模型、每个位点各开一格；tile false 保留共同参考坐标叠加。 |
| hbonds / contacts | 默认 false。使用 ChimeraX 的判定，在位点与可见邻近残基之间绘制。 |

插件通过 [ChimeraX volume zone](https://www.rbvi.ucsf.edu/chimerax/docs/user/commands/volume.html#zone) 的体素遮罩生成独立的局部 Volume，等价于对最终选区执行 `newMap true minimalBounds true`。每个有效位点的局部 map 都自动获得模型 ID，不用另存或重新打开 MRC。需要导出时，在还原场景前使用 `save local.mrc models #ID`，将 `#ID` 换成模型面板中局部 map 的编号。

不同 map 的数值尺度和噪声可能不同。各自源图的阈值适合形状观察，直接比较不同图的绝对密度强弱需先统一标度和等值面标准。请在原图上调好阈值后重新应用。若位点不在图内、阈值下没有可见等值面，或找不到可靠的对应残基，见格子标签和 Log。重复同源链或低序列相似度时应复核实际链号。

## 安装与开发

发布的 wheel 是纯 Python ChimeraX bundle。在 ChimeraX 命令行中将带引号的路径替换为下载后的完整文件路径。

```text
toolshed install "/完整路径/chimerax_muttile-0.4.0-py3-none-any.whl"
```

从仓库的 **Releases** 页面下载安装包。插件使用 ChimeraX 自带的 Python 环境。中文系统界面显示中文，其他系统界面显示英文。两个菜单入口均可打开同一面板。

若需要从源码构建，请在 ChimeraX 命令行执行以下命令，将引号内的路径换为源码目录。

```text
devel build "path/to/source-folder"
```

在源码根目录的终端执行 `python -m unittest discover -s tests -p "test_*.py"` 可验证参数解析。GUI 菜单、模型与密度配准、多位点布局的验证方法见 [英文说明](README.md#build-and-test)。测试模型和密度图均在本地合成，无需下载实验数据。

## 数据与隐私

插件在当前 ChimeraX 会话中处理模型和 map，不含遥测、凭据或上传代码。局部视图和 Log 会显示当前模型名、位点和 map 编号。分享截图前请检查画面中的标签及图片元数据。ChimeraX 导出 PNG 时可能把本机账户名写入 Author 和 Copyright 字段。

坐标变换、映射容差和场景恢复行为见 [SPEC.md](SPEC.md)。

## 许可证

MutTile 采用 [MIT + NO CLAUDE 许可证（MITNC-1.0）](LICENSE)。UCSF ChimeraX 本体单独分发，使用时须遵守 [UCSF 的许可协议](https://github.com/RBVI/ChimeraX/blob/develop/License.md)。MutTile 的许可证不授予额外的 ChimeraX 使用权。
