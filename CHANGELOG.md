# Changelog

## v1.1.0 — 2025-11-27 (代码优化版本)

### 新增功能
- ✅ 添加结构化日志系统 (tracing)
- ✅ 添加 `--verbose/-v` 全局参数，支持DEBUG级别日志
- ✅ 添加集成测试套件 (6个测试用例)
- ✅ 添加单元测试 (utils 和 commands 模块)

### 代码质量改进
- 🔧 开始模块化重构：创建 `src/commands/` 和 `src/utils/` 目录
- 🔧 将 `stats` 命令提取为独立模块 (`src/commands/stats.rs`)
- 🔧 修复多处 `unwrap()` 调用，改用 `unwrap_or_else()` 或 `?` 操作符
- 🔧 增强错误处理，提供更详细的错误信息
- 🔧 优化类型安全，减少 panic 风险

### 文档改进
- 📝 添加了详细的代码优化报告 (`OPTIMIZATION_REPORT.md`)
- 📝 模块内添加单元测试和文档注释

### 技术改进
- ⬆️ 新增依赖：`tracing` (0.1), `tracing-subscriber` (0.3)
- ⬆️ 测试依赖：`tempfile` (3.8)
- 🎯 主入口函数增强，支持日志初始化和错误跟踪

### 后续计划
- 🚧 继续拆分其他命令模块 (filter, demux, find_seq, 等)
- 🚧 提高测试覆盖率至70%+
- 🚧 添加CI/CD流程
- 🚧 配置文件支持

---

## v1.0.0 — 2025-11-21

- 新增 `find_seq` 子命令：在 FASTA/FASTQ（含 `.gz`）中查找指定基序及其反向互补，提取上/下游片段，按每读段唯一窗口计数，输出 CSV（列：`Sequence,UpFlank,DownFlank,ReadsCount`）。
- 增强 `stats` 子命令：新增 `--outfile` 参数导出“序列种类与数量”到 CSV，自动对序列进行大小写归一（转大写）与首尾空白去除，并按计数降序、序列升序排序，CSV 列为：`filename,sequence,count`。
- 完善 `README`：补充各子命令使用示例、输出结构与格式样例，明确 `find_seq` 与 `stats --outfile` 的行为与示例。
- 改进 CLI 帮助：为 `find_seq` 增加简要描述，提升整体可读性。
- 版本标签：创建并推送 `v1.0.0`。