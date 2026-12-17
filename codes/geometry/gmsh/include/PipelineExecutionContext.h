#pragma once

#include <atomic>
#include <chrono>
#include <stdexcept>
#include <string>
#include <utility>

namespace ONEFLOW {

// Identity for one invocation of a pipeline definition or component.
// A context is copied into a child invocation; each child receives a new
// executionId while retaining the rootExecutionId.
struct PipelineExecutionContext
{
    std::string pipelineDefinitionId;
    std::string executionId;
    std::string parentExecutionId;
    std::string rootExecutionId;
    std::string componentId;

    static PipelineExecutionContext CreateRoot(std::string definitionId,
                                               std::string component = {})
    {
        RequireText(definitionId, "pipeline definition ID");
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
        if (IsRoot()) {
            if (rootExecutionId != executionId)
                throw std::invalid_argument(
                    "root execution context must reference itself as root");
        } else {
            RequireText(parentExecutionId, "parent execution ID");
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
        return "pipeline-exec-" + std::to_string(ticks) + "-" +
               std::to_string(number);
    }
};

} // namespace ONEFLOW
