# CI Workflow 架构

## 职责划分

- `.github/workflows/windows.yml`、`linux.yml` 和 `macos.yml` 保留为原生平台入口，负责各自的平台工具链、依赖、构建和原生测试。
- `.github/workflows/python-tools.yml` 负责 Ubuntu/Windows/macOS 共用的 Python Tooling 与 GUI/Runtime 合约矩阵；它不能替代原生平台构建。
- `.github/actions/` 放置可复用的环境准备动作，例如 Python 和 Gmsh 安装。
- 稳定且较长的 CI 脚本应逐步从 workflow YAML 中提取到 `.github/scripts/ci/`。workflow 文件主要负责触发条件、Job 组合、平台选择，以及调用 Action/脚本。

将来新增 reusable workflow 时，文件必须直接放在 `.github/workflows/` 下，例如 `_mesh-validation-case.yml`；GitHub 不会从嵌套子目录发现 reusable workflow。

## 验收层次

1. **常规 CI**：由 push 和 pull request 触发，优先执行编译、单元测试、Python Tooling、GUI 合约和短时集成哨兵测试。
2. **单算例验收**：手动选择一个几何算例和平台，执行完整路线并记录明确证据。
3. **跨平台回归**：对已经通过单算例验收的算例，按阶段在多个平台上复验。

未选择或跳过的验收必须标记为 **NOT RUN**，不能算作 PASS。缺少 Gmsh 时也必须明确报告 NOT RUN，不能静默跳过后视为通过。

## 当前过渡阶段

OECD/NEA–Vattenfall 四路线原生 C++ 验收块已经在 Windows、Linux、macOS 原生 workflow 中改为手动选择，通过 `run_oecd_nea_cpp_validation` dispatch 输入启用。原有执行命令、事件日志检测、报告检查和 artifact 上传均保留；常规 push/PR 不再执行这段最长 45 分钟的验收。

原有 S-bend 扩展验收仍由独立的 `run_extended_mesh_validation` 控制。Linux 和 macOS 仅在手动选择 OECD/NEA 或扩展网格验收时恢复 Gmsh。Windows 保留常规 Gmsh 准备，因为其它日常原生 C++ 几何检查也依赖它。

这是第一步隔离，并非最终拆分。下一阶段建立独立的单算例入口，首先支持 90° Pipe Bend；随后把真正共享的 CI 逻辑提取到 `.github/scripts/ci/` 和 reusable workflow。MSVC/MPI、GCC/MPICH、Apple Clang/Homebrew 等平台构建差异仍应明确保留，不应塞进一个过大的矩阵。


## Python Tooling 中的 OECD/NEA 集成验收

`.github/workflows/python-tools.yml` 中较重的 OECD/NEA Python、Hybrid、原生 C++ 运行时集成及事件证据检查，也统一由 `run_oecd_nea_cpp_validation` 手动输入控制。轻量的 case catalog、route contract 和实现策略单元测试仍保留在常规 Python Tooling CI 中。
