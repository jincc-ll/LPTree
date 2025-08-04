#ifndef QUERY_ALGORITHM_H
#define QUERY_ALGORITHM_H

#include "TGraph.h"
#include "PsIndex.h"
#include "LPTreeDecomposition.h"
#include "DFA.h"
#include <vector>
#include <limits>
#include <set>
#include <algorithm>

class QueryAlgorithm {
private:
	TGraph& graph;
	PS_Index& psIndex;
	LPTreeDecomposition& lpTree;
	DFA& dfa;

public:
	struct QueryResult {
		double cost;
		std::vector<int> path;
		std::vector<int> labels;
		int optimalHub;

		QueryResult() : cost(std::numeric_limits<double>::max()), optimalHub(-1) {}

		bool isValid() const {
			return cost < std::numeric_limits<double>::max();
		}
	};

private:
	// 标签简化函数 - 去除连续重复标签
	std::vector<int> simplifyLabels(const std::vector<int>& labels) {
		if (labels.empty()) return labels;

		std::vector<int> simplified;
		simplified.push_back(labels[0]);

		for (size_t i = 1; i < labels.size(); i++) {
			if (labels[i] != labels[i - 1]) {
				simplified.push_back(labels[i]);
			}
		}

		return simplified;
	}

	// 检查是否为子序列匹配
	bool isSubsequenceMatch(const std::vector<int>& pathLabels,
		const std::vector<int>& requiredLabels) {
		if (requiredLabels.empty()) return true;

		size_t j = 0;
		for (size_t i = 0; i < pathLabels.size() && j < requiredLabels.size(); i++) {
			if (pathLabels[i] == requiredLabels[j]) {
				j++;
			}
		}
		return j == requiredLabels.size();
	}

	// 灵活匹配函数 - 支持双向前缀匹配
	bool isFlexibleMatch(const std::vector<int>& pathLabels,
		const std::vector<int>& requiredLabels) {
		if (requiredLabels.empty()) return true;
		if (pathLabels.empty()) return false;

		// 情况1：完全匹配
		if (pathLabels == requiredLabels) return true;

		// 情况2：路径是要求的前缀 [1] vs [1,2] 
		if (pathLabels.size() <= requiredLabels.size()) {
			bool isPrefix = true;
			for (size_t i = 0; i < pathLabels.size(); i++) {
				if (pathLabels[i] != requiredLabels[i]) {
					isPrefix = false;
					break;
				}
			}
			if (isPrefix) return true;
		}

		// 情况3：要求是路径的前缀 [1,2] vs [1,2,3]
		if (requiredLabels.size() <= pathLabels.size()) {
			bool isPrefix = true;
			for (size_t i = 0; i < requiredLabels.size(); i++) {
				if (pathLabels[i] != requiredLabels[i]) {
					isPrefix = false;
					break;
				}
			}
			if (isPrefix) return true;
		}

		// 情况4：子序列匹配
		return isSubsequenceMatch(pathLabels, requiredLabels);
	}

	// 灵活的标签验证函数
	bool validateLabelsFlexible(const std::vector<int>& pathLabels,
		const std::vector<int>& requiredLabels) {
		// 先简化标签序列，去除连续重复
		std::vector<int> simplifiedLabels = simplifyLabels(pathLabels);

		// 如果没有标签约束，只需要DFA验证
		if (requiredLabels.empty()) {
			if (simplifiedLabels.empty()) return false;
			dfa.reset();
			return dfa.validatePath(simplifiedLabels);
		}

		// 检查是否匹配模式
		if (!isFlexibleMatch(simplifiedLabels, requiredLabels)) {
			return false;
		}

		// 通过模式匹配后，还需要DFA验证
		dfa.reset();
		return dfa.validatePath(simplifiedLabels);
	}

	// 重建路径
	std::vector<int> reconstructPath(int source, int target, int hub) {
		std::vector<int> path;

		if (source == target) {
			path.push_back(source);
		}
		else if (hub == target) {
			// 直接到达：source -> target
			path.push_back(source);
			path.push_back(target);
		}
		else if (hub == source) {
			// 直接出发：source -> target
			path.push_back(source);
			path.push_back(target);
		}
		else {
			// 通过中间hub：source -> hub -> target
			if (source != hub) {
				path.push_back(source);
			}
			path.push_back(hub);
			if (hub != target) {
				path.push_back(target);
			}
		}

		return path;
	}

public:
	QueryAlgorithm(TGraph& g, PS_Index& ps, LPTreeDecomposition& lp, DFA& automaton)
		: graph(g), psIndex(ps), lpTree(lp), dfa(automaton) {}

	// 核心查询函数
	QueryResult query(int source, int target, double departureTime,
		const std::vector<int>& requiredLabels = {}) {
		QueryResult result;

		const auto& L_out = psIndex.getLOut();
		const auto& L_in = psIndex.getLIn();

		auto outIt = L_out.find(source);
		auto inIt = L_in.find(target);

		if (outIt == L_out.end() && inIt == L_in.end()) {
			return result; // 都没找到
		}

		double minCost = std::numeric_limits<double>::max();
		const PS_Index::IndexEntry* bestOutEntry = nullptr;
		const PS_Index::IndexEntry* bestInEntry = nullptr;
		int bestHub = -1;
		std::vector<int> bestLabels;

		// 情况1：通过中间hub（需要交集）
		if (outIt != L_out.end() && inIt != L_in.end()) {
			for (const auto& outEntry : outIt->second) {
				for (const auto& inEntry : inIt->second) {
					if (outEntry.hub == inEntry.hub) {
						std::vector<int> fullLabels = outEntry.path_labels;
						fullLabels.insert(fullLabels.end(),
							inEntry.path_labels.begin(),
							inEntry.path_labels.end());

						if (validateLabelsFlexible(fullLabels, requiredLabels)) {
							double costToHub = psIndex.evaluatePIDSeq(outEntry.pid_seq, departureTime);
							double arrivalTime = departureTime + costToHub;
							double costFromHub = psIndex.evaluatePIDSeq(inEntry.pid_seq, arrivalTime);
							double totalCost = costToHub + costFromHub;

							if (totalCost < minCost) {
								minCost = totalCost;
								bestOutEntry = &outEntry;
								bestInEntry = &inEntry;
								bestHub = outEntry.hub;
								bestLabels = simplifyLabels(fullLabels);
							}
						}
					}
				}
			}
		}

		// 情况2：直接到达（L_out[source] 中 hub 是 target）
		if (outIt != L_out.end()) {
			for (const auto& outEntry : outIt->second) {
				if (outEntry.hub == target) {
					if (validateLabelsFlexible(outEntry.path_labels, requiredLabels)) {
						double totalCost = psIndex.evaluatePIDSeq(outEntry.pid_seq, departureTime);

						if (totalCost < minCost) {
							minCost = totalCost;
							bestOutEntry = &outEntry;
							bestInEntry = nullptr;
							bestHub = target;
							bestLabels = simplifyLabels(outEntry.path_labels);
						}
					}
				}
			}
		}

		// 情况3：直接出发（L_in[target] 中 hub 是 source）
		if (inIt != L_in.end()) {
			for (const auto& inEntry : inIt->second) {
				if (inEntry.hub == source) {
					if (validateLabelsFlexible(inEntry.path_labels, requiredLabels)) {
						double totalCost = psIndex.evaluatePIDSeq(inEntry.pid_seq, departureTime);

						if (totalCost < minCost) {
							minCost = totalCost;
							bestOutEntry = nullptr;
							bestInEntry = &inEntry;
							bestHub = source;
							bestLabels = simplifyLabels(inEntry.path_labels);
						}
					}
				}
			}
		}

		if (minCost < std::numeric_limits<double>::max()) {
			result.cost = minCost;
			result.optimalHub = bestHub;
			result.labels = bestLabels;
			result.path = reconstructPath(source, target, bestHub);
		}

		return result;
	}

	// 主查询函数 - 带标签约束
	QueryResult queryWithPattern(int source, int target, double departureTime,
		const std::vector<int>& requiredLabels) {
		return query(source, target, departureTime, requiredLabels);
	}

	// 主查询函数 - 无标签约束，只用DFA
	QueryResult queryWithDFA(int source, int target, double departureTime) {
		return query(source, target, departureTime, {});
	}

	// 调试函数
	void debugQuery(int source, int target, double departureTime,
		const std::vector<int>& requiredLabels = {}) {
		std::cout << "\n===== Enhanced Query Debug: " << source << " -> " << target
			<< " at time " << departureTime;
		if (!requiredLabels.empty()) {
			std::cout << " with pattern [";
			for (size_t i = 0; i < requiredLabels.size(); i++) {
				std::cout << requiredLabels[i];
				if (i < requiredLabels.size() - 1) std::cout << " ";
			}
			std::cout << "] (flexible matching)";
		}
		std::cout << " =====" << std::endl;

		const auto& L_out = psIndex.getLOut();
		const auto& L_in = psIndex.getLIn();

		auto outIt = L_out.find(source);
		auto inIt = L_in.find(target);

		std::cout << "L_out[" << source << "]: " << (outIt != L_out.end() ? "FOUND" : "NOT FOUND") << std::endl;
		std::cout << "L_in[" << target << "]: " << (inIt != L_in.end() ? "FOUND" : "NOT FOUND") << std::endl;

		int validCount = 0;

		// 检查情况1：通过中间hub
		if (outIt != L_out.end() && inIt != L_in.end()) {
			std::cout << "\n1. Via intermediate hubs:" << std::endl;
			for (const auto& outEntry : outIt->second) {
				for (const auto& inEntry : inIt->second) {
					if (outEntry.hub == inEntry.hub) {
						std::vector<int> fullLabels = outEntry.path_labels;
						fullLabels.insert(fullLabels.end(),
							inEntry.path_labels.begin(),
							inEntry.path_labels.end());

						std::vector<int> simplified = simplifyLabels(fullLabels);
						std::cout << "  Hub " << outEntry.hub << ": [";
						for (size_t i = 0; i < simplified.size(); i++) {
							std::cout << simplified[i];
							if (i < simplified.size() - 1) std::cout << " ";
						}
						std::cout << "] ";

						if (validateLabelsFlexible(fullLabels, requiredLabels)) {
							std::cout << "MATCH";
							validCount++;

							// 显示匹配类型
							if (simplified == requiredLabels) {
								std::cout << " (exact)";
							}
							else if (simplified.size() <= requiredLabels.size() &&
								isFlexibleMatch(simplified, requiredLabels)) {
								std::cout << " (path_prefix)";
							}
							else if (requiredLabels.size() <= simplified.size() &&
								isFlexibleMatch(simplified, requiredLabels)) {
								std::cout << " (required_prefix)";
							}
							else if (isSubsequenceMatch(simplified, requiredLabels)) {
								std::cout << " (subsequence)";
							}
						}
						else {
							std::cout << "NO MATCH";
						}
						std::cout << std::endl;
					}
				}
			}
		}

		// 检查情况2：直接到达
		if (outIt != L_out.end()) {
			std::cout << "\n2. Direct to target (L_out[" << source << "] -> " << target << "):" << std::endl;
			for (const auto& outEntry : outIt->second) {
				if (outEntry.hub == target) {
					std::vector<int> simplified = simplifyLabels(outEntry.path_labels);
					std::cout << "  Direct path: [";
					for (size_t i = 0; i < simplified.size(); i++) {
						std::cout << simplified[i];
						if (i < simplified.size() - 1) std::cout << " ";
					}
					std::cout << "] ";

					if (validateLabelsFlexible(outEntry.path_labels, requiredLabels)) {
						std::cout << "MATCH";
						validCount++;

						// 显示匹配类型
						if (simplified == requiredLabels) {
							std::cout << " (exact)";
						}
						else if (simplified.size() <= requiredLabels.size() &&
							isFlexibleMatch(simplified, requiredLabels)) {
							std::cout << " (path_prefix)";
						}
						else if (requiredLabels.size() <= simplified.size() &&
							isFlexibleMatch(simplified, requiredLabels)) {
							std::cout << " (required_prefix)";
						}
						else if (isSubsequenceMatch(simplified, requiredLabels)) {
							std::cout << " (subsequence)";
						}
					}
					else {
						std::cout << "NO MATCH";
					}
					std::cout << std::endl;
				}
			}
		}

		// 检查情况3：直接出发
		if (inIt != L_in.end()) {
			std::cout << "\n3. Direct from source (L_in[" << target << "] <- " << source << "):" << std::endl;
			for (const auto& inEntry : inIt->second) {
				if (inEntry.hub == source) {
					std::vector<int> simplified = simplifyLabels(inEntry.path_labels);
					std::cout << "  Reverse path: [";
					for (size_t i = 0; i < simplified.size(); i++) {
						std::cout << simplified[i];
						if (i < simplified.size() - 1) std::cout << " ";
					}
					std::cout << "] ";

					if (validateLabelsFlexible(inEntry.path_labels, requiredLabels)) {
						std::cout << "MATCH";
						validCount++;

						// 显示匹配类型
						if (simplified == requiredLabels) {
							std::cout << " (exact)";
						}
						else if (simplified.size() <= requiredLabels.size() &&
							isFlexibleMatch(simplified, requiredLabels)) {
							std::cout << " (path_prefix)";
						}
						else if (requiredLabels.size() <= simplified.size() &&
							isFlexibleMatch(simplified, requiredLabels)) {
							std::cout << " (required_prefix)";
						}
						else if (isSubsequenceMatch(simplified, requiredLabels)) {
							std::cout << " (subsequence)";
						}
					}
					else {
						std::cout << "NO MATCH";
					}
					std::cout << std::endl;
				}
			}
		}

		std::cout << "\nTotal valid candidates: " << validCount << std::endl;

		// 执行查询
		QueryResult result = query(source, target, departureTime, requiredLabels);

		if (result.isValid()) {
			std::cout << "Best result found!" << std::endl;
			std::cout << "  Cost: " << result.cost << std::endl;
			std::cout << "  Hub: " << result.optimalHub << std::endl;
			std::cout << "  Labels: [";
			for (size_t i = 0; i < result.labels.size(); i++) {
				std::cout << result.labels[i];
				if (i < result.labels.size() - 1) std::cout << " ";
			}
			std::cout << "]" << std::endl;
			std::cout << "  Path: ";
			for (size_t i = 0; i < result.path.size(); i++) {
				std::cout << result.path[i];
				if (i < result.path.size() - 1) std::cout << " -> ";
			}
			std::cout << std::endl;
		}
		else {
			std::cout << "No valid path found" << std::endl;
		}

		std::cout << "=================================" << std::endl;
	}
};

#endif // QUERY_ALGORITHM_H