#pragma once

#include <atomic>
#include <chrono>
#include <random>
#include <stdexcept>
#include <string>
#include <utility>

namespace ONEFLOW {

// pipelineDefinitionId is a stable, globally qualified workflow-definition ID.
// executionId identifies one invocation; parentExecutionId and rootExecutionId
// connect nested invocations. componentId identifies a unique slot in the
// parent workflow (or the entry point for a root invocation).
struct PipelineExecutionContext
{
    std::string pipelineDefinitionId;
    std::string executionId;
    std::string parentExecutionId;
    std::string rootExecutionId;
    std::string componentId;

    static PipelineExecutionContext CreateRoot(std::string definitionId,
                                               std::string component)
    {
        RequireText(definitionId, "pipeline definition ID");
        RequireText(component, "component ID");
        PipelineExecutionContext context;
        context.pipelineDefinitionId = std::move(definitionId);
        context.executionId = NextExecutionId();
        context.rootExecutionId = context.executionId;
        context.componentId = std::move(component);
        return context;
    }

    PipelineExecutionContext CreateChild(std::string definitionId,
                                          std::string component) const
    {
        Validate();
        RequireText(definitionId, "child pipeline definition ID");
        RequireText(component, "component ID");
        PipelineExecutionContext child;
        child.pipelineDefinitionId = std::move(definitionId);
        child.executionId = NextExecutionId();
        child.parentExecutionId = executionId;
        child.rootExecutionId = rootExecutionId;
        child.componentId = std::move(component);
        return child;
    }

    bool IsRoot() const noexcept { return parentExecutionId.empty(); }

    void Validate() const
    {
        RequireText(pipelineDefinitionId, "pipeline definition ID");
        RequireText(executionId, "execution ID");
        RequireText(rootExecutionId, "root execution ID");
        RequireText(componentId, "component ID");
        if (IsRoot()) {
            if (rootExecutionId != executionId)
                throw std::invalid_argument(
                    "root execution context must reference itself as root");
        } else {
            RequireText(parentExecutionId, "parent execution ID");
            if (parentExecutionId == executionId)
                throw std::invalid_argument(
                    "execution context cannot be its own parent");
            if (rootExecutionId == executionId)
                throw std::invalid_argument(
                    "child execution ID must differ from root execution ID");
        }
    }

private:
    static void RequireText(const std::string& value, const char* label)
    {
        if (value.empty())
            throw std::invalid_argument(std::string(label) + " must not be empty");
    }

    static std::string NextExecutionId()
    {
        static std::atomic<unsigned long long> sequence{0};
        const auto ticks = std::chrono::steady_clock::now()
            .time_since_epoch().count();
        const auto number = sequence.fetch_add(1, std::memory_order_relaxed) + 1;
        unsigned long long entropy = 0;
        try {
            std::random_device source;
            entropy = (static_cast<unsigned long long>(source()) << 32) ^
                      static_cast<unsigned long long>(source());
        } catch (...) {
            // The monotonic clock and process-local sequence remain as fallback.
        }
        return "pipeline-exec-" + std::to_string(ticks) + "-" +
               std::to_string(entropy) + "-" + std::to_string(number);
    }
};

} // namespace ONEFLOW
