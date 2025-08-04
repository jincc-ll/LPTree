#ifndef TDLCR_LP_TREEDECOMPOSITION_H
#define TDLCR_LP_TREEDECOMPOSITION_H

#include "TGraph.h"
#include "PLF.h"
#include <vector>
#include <set>
#include <unordered_map>
#include <unordered_set>
#include <algorithm>
#include <memory>
#include <iostream>
#include <sstream>
#include <cmath>
#include <climits>

// 优化的TreeNode结构 - 使用int而不是指针
struct TreeNode {
	int vertex;
	std::vector<int> bag;
	std::set<int> labels;
	int parent;                    // 改为int，-1表示无父节点
	std::vector<int> children;     // 改为int向量

	std::unordered_map<int, PLF> outTravelFunctions;
	std::unordered_map<int, PLF> inTravelFunctions;
	std::unordered_map<int, std::vector<int>> outLabels;
	std::unordered_map<int, std::vector<int>> inLabels;

	TreeNode(int v) : vertex(v), parent(-1) {
		bag.reserve(20);        // 预分配空间
		children.reserve(6);    // 预分配空间
	}

	void print() const {
		std::cout << "Node " << vertex << " - Bag: {";
		for (size_t i = 0; i < bag.size(); i++) {
			std::cout << bag[i];
			if (i < bag.size() - 1) std::cout << " ";
		}
		std::cout << "}";

		if (parent != -1) {
			std::cout << " - Parent: " << parent;
		}

		if (!children.empty()) {
			std::cout << " - Children: {";
			for (size_t i = 0; i < children.size(); i++) {
				std::cout << children[i];
				if (i < children.size() - 1) std::cout << " ";
			}
			std::cout << "}";
		}
		std::cout << std::endl;

		if (!outTravelFunctions.empty()) {
			std::cout << "  OutTravelFunctions (v->w):" << std::endl;
			for (auto it = outTravelFunctions.begin(); it != outTravelFunctions.end(); ++it) {
				int w = it->first;
				const PLF& plf = it->second;
				std::cout << "    " << vertex << " -> " << w << " | PLF: ";
				if (plf.f && !plf.f->empty()) {
					std::cout << "[";
					for (size_t j = 0; j < plf.f->size(); j++) {
						const Segment& seg = (*plf.f)[j];
						std::cout << "(" << seg.t << ", " << seg.w << ")";
						if (j < plf.f->size() - 1) std::cout << ", ";
					}
					std::cout << "]";
				}
				else {
					std::cout << "Empty";
				}

				auto labelIt = outLabels.find(w);
				if (labelIt != outLabels.end() && !labelIt->second.empty()) {
					std::cout << " | Labels: [";
					for (size_t j = 0; j < labelIt->second.size(); j++) {
						std::cout << labelIt->second[j];
						if (j < labelIt->second.size() - 1) std::cout << " ";
					}
					std::cout << "]";
				}
				std::cout << std::endl;
			}
		}

		if (!inTravelFunctions.empty()) {
			std::cout << "  InTravelFunctions (u->v):" << std::endl;
			for (auto it = inTravelFunctions.begin(); it != inTravelFunctions.end(); ++it) {
				int u = it->first;
				const PLF& plf = it->second;
				std::cout << "    " << u << " -> " << vertex << " | PLF: ";
				if (plf.f && !plf.f->empty()) {
					std::cout << "[";
					for (size_t j = 0; j < plf.f->size(); j++) {
						const Segment& seg = (*plf.f)[j];
						std::cout << "(" << seg.t << ", " << seg.w << ")";
						if (j < plf.f->size() - 1) std::cout << ", ";
					}
					std::cout << "]";
				}
				else {
					std::cout << "Empty";
				}

				auto labelIt = inLabels.find(u);
				if (labelIt != inLabels.end() && !labelIt->second.empty()) {
					std::cout << " | Labels: [";
					for (size_t j = 0; j < labelIt->second.size(); j++) {
						std::cout << labelIt->second[j];
						if (j < labelIt->second.size() - 1) std::cout << " ";
					}
					std::cout << "]";
				}
				std::cout << std::endl;
			}
		}

		if (!labels.empty()) {
			std::cout << "  Labels: {";
			for (auto it = labels.begin(); it != labels.end(); ) {
				std::cout << *it;
				if (++it != labels.end()) {
					std::cout << " ";
				}
			}
			std::cout << "}" << std::endl;
		}

		std::cout << std::endl;
	}
};

class LPTreeDecomposition {
private:
	TGraph& graph;
	std::vector<int> eliminationOrder;
	std::vector<TreeNode*> treeNodes;
	std::vector<int> orderIndex;
	std::unordered_map<int, int> vertexToNodeIndex;  // 顶点到节点索引的映射

	std::vector<std::unordered_map<int, PLF>> globalOutTravel;
	std::vector<std::unordered_map<int, PLF>> globalInTravel;
	std::vector<std::unordered_map<int, std::vector<int>>> globalOutLabels;
	std::vector<std::unordered_map<int, std::vector<int>>> globalInLabels;

	// 添加缓存机制
	mutable std::unordered_map<uint64_t, PLF> travelFunctionCache;
	mutable std::unordered_map<uint64_t, std::vector<int>> labelSequenceCache;
	static const size_t MAX_CACHE_SIZE = 50000;

	// 生成缓存键
	inline uint64_t makeKey(int u, int v) const {
		return (static_cast<uint64_t>(u) << 32) | static_cast<uint64_t>(v);
	}

	// 清理缓存
	void clearCacheIfNeeded() const {
		if (travelFunctionCache.size() > MAX_CACHE_SIZE) {
			travelFunctionCache.clear();
		}
		if (labelSequenceCache.size() > MAX_CACHE_SIZE) {
			labelSequenceCache.clear();
		}
	}

	// 优化的PLF评估函数 - 使用二分搜索
	inline double evalPLF(const PLF& plf, double t) const {
		if (!plf.f || plf.f->empty()) return 0.0;

		const std::vector<Segment>& segments = *plf.f;
		const size_t size = segments.size();

		if (t <= segments[0].t) return segments[0].w;
		if (t >= segments[size - 1].t) return segments[size - 1].w;

		// 二分搜索找到正确的区间
		size_t left = 0, right = size - 1;
		while (left < right - 1) {
			size_t mid = (left + right) / 2;
			if (segments[mid].t <= t) {
				left = mid;
			}
			else {
				right = mid;
			}
		}

		const Segment& seg1 = segments[left];
		const Segment& seg2 = segments[right];

		if (std::abs(seg2.t - seg1.t) < 1e-9) return seg1.w;

		double ratio = (t - seg1.t) / (seg2.t - seg1.t);
		return seg1.w + ratio * (seg2.w - seg1.w);
	}

	// 优化的标签简化函数
	std::vector<int> simplifyLabels(const std::vector<int>& labels) {
		if (labels.size() <= 1) return labels;

		std::vector<int> simplified;
		simplified.reserve(labels.size());
		simplified.push_back(labels[0]);

		for (size_t i = 1; i < labels.size(); i++) {
			if (labels[i] != labels[i - 1]) {
				simplified.push_back(labels[i]);
			}
		}

		simplified.shrink_to_fit();  // 释放多余内存
		return simplified;
	}

	// 大幅优化的函数组合
	std::pair<PLF, std::vector<int>> combineTravelFunctionsWithLabels(int u, int v, int w) {
		PLF plfUV = getTravelFunction(u, v);
		PLF plfVW = getTravelFunction(v, w);
		std::vector<int> labelsUV = getLabelsSequence(u, v);
		std::vector<int> labelsVW = getLabelsSequence(v, w);

		PLF resultPLF;
		std::vector<int> resultLabels;

		if (!plfUV.f || plfUV.f->empty() || !plfVW.f || plfVW.f->empty()) {
			return std::make_pair(resultPLF, resultLabels);
		}

		// 优化标签合并
		resultLabels.reserve(labelsUV.size() + labelsVW.size());
		resultLabels = labelsUV;
		resultLabels.insert(resultLabels.end(), labelsVW.begin(), labelsVW.end());
		resultLabels = simplifyLabels(resultLabels);

		// 使用vector而不是set来收集关键时间点（更快）
		std::vector<double> keyTimes;
		keyTimes.reserve(plfUV.f->size() + plfVW.f->size() +
			plfUV.f->size() * plfVW.f->size() + 2);

		keyTimes.push_back(0.0);
		keyTimes.push_back(100.0);

		// 收集所有关键时间点
		for (const Segment& seg : *plfUV.f) {
			keyTimes.push_back(seg.t);
		}
		for (const Segment& seg : *plfVW.f) {
			keyTimes.push_back(seg.t);
		}

		// 添加组合时间点
		for (const Segment& segUV : *plfUV.f) {
			for (const Segment& segVW : *plfVW.f) {
				double arrivalTime = segUV.t + segUV.w;
				if (arrivalTime >= 0 && arrivalTime <= 100) {
					keyTimes.push_back(arrivalTime);
				}
			}
		}

		// 排序并去重
		std::sort(keyTimes.begin(), keyTimes.end());
		keyTimes.erase(std::unique(keyTimes.begin(), keyTimes.end(),
			[](double a, double b) { return std::abs(a - b) < 1e-9; }),
			keyTimes.end());

		// 只保留有效范围内的时间点
		std::vector<double> validTimes;
		validTimes.reserve(keyTimes.size());
		for (double t : keyTimes) {
			if (t >= 0 && t <= 100) {
				validTimes.push_back(t);
			}
		}

		// 构建结果PLF
		if (!resultPLF.f) {
			resultPLF.f = std::make_shared<std::vector<Segment>>();
		}
		resultPLF.f->reserve(validTimes.size());

		double lastVal = -1;
		for (double t : validTimes) {
			double timeUV = evalPLF(plfUV, t);
			double timeVW = evalPLF(plfVW, t + timeUV);
			double totalTime = timeUV + timeVW;

			if (resultPLF.f->empty() || std::abs(totalTime - lastVal) > 1e-6) {
				resultPLF.f->emplace_back(t, totalTime);
				lastVal = totalTime;
			}
		}

		resultPLF.simplify();

		// 清理缓存
		clearCacheIfNeeded();

		return std::make_pair(resultPLF, resultLabels);
	}

	// 优化的标签序列获取
	std::vector<int> getLabelsSequence(int u, int v) {
		uint64_t key = makeKey(u, v);

		// 检查缓存
		auto it = labelSequenceCache.find(key);
		if (it != labelSequenceCache.end()) {
			return it->second;
		}

		std::vector<int> result;

		// 快速查找全局标签
		if (u >= 0 && u < static_cast<int>(globalOutLabels.size())) {
			auto outIt = globalOutLabels[u].find(v);
			if (outIt != globalOutLabels[u].end()) {
				result = outIt->second;
				labelSequenceCache[key] = result;
				return result;
			}
		}

		if (v >= 0 && v < static_cast<int>(globalInLabels.size())) {
			auto inIt = globalInLabels[v].find(u);
			if (inIt != globalInLabels[v].end()) {
				result = inIt->second;
				labelSequenceCache[key] = result;
				return result;
			}
		}

		// 搜索直接边
		for (int j = graph.head[u]; j != -1; j = graph.next[j]) {
			if (j < static_cast<int>(graph.edgeValid.size()) && graph.edgeValid[j] && graph.adjv[j] == v) {
				auto labelIt = graph.label.find(j);
				if (labelIt != graph.label.end()) {
					result = std::vector<int>{ labelIt->second };
				}
				labelSequenceCache[key] = result;
				return result;
			}
		}

		for (int j = graph.head[v]; j != -1; j = graph.next[j]) {
			if (j < static_cast<int>(graph.edgeValid.size()) && graph.edgeValid[j] && graph.adjv[j] == u) {
				auto labelIt = graph.label.find(j);
				if (labelIt != graph.label.end()) {
					result = std::vector<int>{ labelIt->second };
				}
				labelSequenceCache[key] = result;
				return result;
			}
		}

		labelSequenceCache[key] = result;
		return result;
	}

public:
	LPTreeDecomposition(TGraph& g) : graph(g) {
		graph.getvertexorder(eliminationOrder);

		// 预分配所有容器
		globalOutTravel.resize(graph.n);
		globalInTravel.resize(graph.n);
		globalOutLabels.resize(graph.n);
		globalInLabels.resize(graph.n);

		orderIndex.resize(graph.n, -1);
		for (size_t i = 0; i < eliminationOrder.size(); i++) {
			orderIndex[eliminationOrder[i]] = static_cast<int>(i);
		}

		// 批量初始化全局旅行函数
		initializeGlobalTravelFunctions();
	}

	~LPTreeDecomposition() {
		for (auto node : treeNodes) {
			delete node;
		}
	}

private:
	// 分离的初始化函数
	void initializeGlobalTravelFunctions() {
		for (int u = 0; u < static_cast<int>(graph.n); u++) {
			for (int j = graph.head[u]; j != -1; j = graph.next[j]) {
				if (j < static_cast<int>(graph.edgeValid.size()) && graph.edgeValid[j]) {
					int v = graph.adjv[j];
					PLF plf = graph.weights[j];
					plf.simplify();
					auto labelIt = graph.label.find(j);
					int label = (labelIt != graph.label.end()) ? labelIt->second : 0;

					globalOutTravel[u][v] = std::move(plf);
					globalInTravel[v][u] = globalOutTravel[u][v];
					globalOutLabels[u][v] = std::vector<int>{ label };
					globalInLabels[v][u] = std::vector<int>{ label };
				}
			}

			for (int j = graph.rhead[u]; j != -1; j = graph.rnext[j]) {
				if (j < static_cast<int>(graph.edgeValid.size()) && graph.edgeValid[j]) {
					int from = graph.radjv[j];
					PLF plf = graph.weights[j];
					plf.simplify();
					auto labelIt = graph.label.find(j);
					int label = (labelIt != graph.label.end()) ? labelIt->second : 0;

					globalOutTravel[from][u] = std::move(plf);
					globalInTravel[u][from] = globalOutTravel[from][u];
					globalOutLabels[from][u] = std::vector<int>{ label };
					globalInLabels[u][from] = std::vector<int>{ label };
				}
			}
		}
	}

public:
	// 优化的旅行函数获取
	PLF getTravelFunction(int u, int v) {
		uint64_t key = makeKey(u, v);

		// 检查缓存
		auto it = travelFunctionCache.find(key);
		if (it != travelFunctionCache.end()) {
			return it->second;
		}

		PLF result;

		if (u >= 0 && u < static_cast<int>(globalOutTravel.size())) {
			auto outIt = globalOutTravel[u].find(v);
			if (outIt != globalOutTravel[u].end()) {
				result = outIt->second;
				travelFunctionCache[key] = result;
				return result;
			}
		}

		if (v >= 0 && v < static_cast<int>(globalInTravel.size())) {
			auto inIt = globalInTravel[v].find(u);
			if (inIt != globalInTravel[v].end()) {
				result = inIt->second;
				travelFunctionCache[key] = result;
				return result;
			}
		}

		// 直接边搜索
		for (int j = graph.head[u]; j != -1; j = graph.next[j]) {
			if (j < static_cast<int>(graph.edgeValid.size()) && graph.edgeValid[j] && graph.adjv[j] == v) {
				result = graph.weights[j];
				result.simplify();
				travelFunctionCache[key] = result;
				return result;
			}
		}

		for (int j = graph.head[v]; j != -1; j = graph.next[j]) {
			if (j < static_cast<int>(graph.edgeValid.size()) && graph.edgeValid[j] && graph.adjv[j] == u) {
				result = graph.weights[j];
				result.simplify();
				travelFunctionCache[key] = result;
				return result;
			}
		}

		travelFunctionCache[key] = result;
		return result;
	}
	int count = 0;
	// 修改的顶点消除函数
	void eliminateVertex(int v) {
		// 使用graph的方法获取邻居
		count++;
		if (count > 200000) { return; }
		std::vector<int> neighbors = graph.getValidNeighbors(v);

		// 预计算新边信息
		struct NewEdgeInfo {
			int u, w;
			PLF plf_uw, plf_wu;
			std::vector<int> labels_uw, labels_wu;
		};

		std::vector<NewEdgeInfo> newEdges;
		newEdges.reserve(neighbors.size() * neighbors.size() / 2);

		for (size_t i = 0; i < neighbors.size(); i++) {
			for (size_t j = i + 1; j < neighbors.size(); j++) {
				int u = neighbors[i];
				int w = neighbors[j];

				// 使用graph的方法检查边是否存在
				if (!graph.hasValidEdge(u, w)) {
					auto result_uw = combineTravelFunctionsWithLabels(u, v, w);
					auto result_wu = combineTravelFunctionsWithLabels(w, v, u);

					newEdges.push_back({
						u, w,
						std::move(result_uw.first), std::move(result_wu.first),
						std::move(result_uw.second), std::move(result_wu.second)
						});
				}
			}
		}

		// 将新边添加到graph中
		for (const auto& edge : newEdges) {
			// 创建标签（取第一个标签作为新边的标签）
			int newLabel = 0;
			if (!edge.labels_uw.empty()) {
				newLabel = edge.labels_uw[0];
			}

			// 添加u->w的边
			graph.addEdge(edge.u, edge.w, edge.plf_uw, newLabel);

			// 更新全局数据结构
			globalOutTravel[edge.u][edge.w] = edge.plf_uw;
			globalInTravel[edge.w][edge.u] = edge.plf_uw;
			globalOutTravel[edge.w][edge.u] = edge.plf_wu;
			globalInTravel[edge.u][edge.w] = edge.plf_wu;

			globalOutLabels[edge.u][edge.w] = edge.labels_uw;
			globalInLabels[edge.w][edge.u] = edge.labels_uw;
			globalOutLabels[edge.w][edge.u] = edge.labels_wu;
			globalInLabels[edge.u][edge.w] = edge.labels_wu;
		}

		cout << count << endl;

		// 在graph中消除顶点
		graph.eliminateVertex(v);
	}

	TreeNode* build() {
		treeNodes.clear();
		treeNodes.reserve(eliminationOrder.size());
		vertexToNodeIndex.clear();

		int count = 0;
		for (int v : eliminationOrder) {
			count++;
			TreeNode* node = new TreeNode(v);

			// 使用graph的方法获取邻居构建bag
			std::vector<int> neighbors = graph.getValidNeighbors(v);
			node->bag.push_back(v);
			node->bag.reserve(neighbors.size() + 1);
			for (int neighbor : neighbors) {
				node->bag.push_back(neighbor);
			}

			// 收集所有标签
			std::set<int> allLabels;
			for (int j = graph.head[v]; j != -1; j = graph.next[j]) {
				if (j < static_cast<int>(graph.edgeValid.size()) && graph.edgeValid[j]) {
					auto labelIt = graph.label.find(j);
					if (labelIt != graph.label.end()) {
						allLabels.insert(labelIt->second);
					}
				}
			}
			for (int j = graph.rhead[v]; j != -1; j = graph.rnext[j]) {
				if (j < static_cast<int>(graph.edgeValid.size()) && graph.edgeValid[j]) {
					auto labelIt = graph.label.find(j);
					if (labelIt != graph.label.end()) {
						allLabels.insert(labelIt->second);
					}
				}
			}

			for (int w : node->bag) {
				if (w == v) continue;
				std::vector<int> labels = getLabelsSequence(v, w);
				allLabels.insert(labels.begin(), labels.end());
				labels = getLabelsSequence(w, v);
				allLabels.insert(labels.begin(), labels.end());
			}

			node->labels = allLabels;

			// 设置旅行函数
			for (int w : node->bag) {
				if (w == v) continue;

				auto outIt = globalOutTravel[v].find(w);
				if (outIt != globalOutTravel[v].end()) {
					node->outTravelFunctions[w] = outIt->second;
					node->outLabels[w] = globalOutLabels[v][w];
				}

				auto inIt = globalOutTravel[w].find(v);
				if (inIt != globalOutTravel[w].end()) {
					node->inTravelFunctions[w] = inIt->second;
					node->inLabels[w] = globalOutLabels[w][v];
				}
			}

			// 建立顶点到节点索引的映射
			vertexToNodeIndex[v] = treeNodes.size();

			eliminateVertex(v);
			treeNodes.push_back(node);

			std::cout << count << std::endl;
		}

		// 构建父子关系
		buildParentChildRelations();
		propagateLabels();

		return treeNodes.empty() ? nullptr : treeNodes[0];
	}

private:
	void buildParentChildRelations() {
		for (size_t i = 0; i < treeNodes.size(); i++) {
			TreeNode* node = treeNodes[i];
			int v = node->vertex;

			int minOrder = INT_MAX;
			int parentVertex = -1;

			for (int u : node->bag) {
				if (u == v) continue;

				if (u >= 0 && u < static_cast<int>(orderIndex.size()) && orderIndex[u] < minOrder) {
					minOrder = orderIndex[u];
					parentVertex = u;
				}
			}

			if (parentVertex != -1) {
				// 使用顶点ID而不是指针
				node->parent = parentVertex;

				// 找到父节点并添加子节点
				auto parentIt = vertexToNodeIndex.find(parentVertex);
				if (parentIt != vertexToNodeIndex.end()) {
					int parentIndex = parentIt->second;
					if (parentIndex >= 0 && parentIndex < static_cast<int>(treeNodes.size())) {
						treeNodes[parentIndex]->children.push_back(v);
					}
				}
			}
		}
	}

public:
	void propagateLabels() {
		for (int i = static_cast<int>(treeNodes.size()) - 1; i >= 0; i--) {
			TreeNode* node = treeNodes[i];

			// 使用顶点ID查找子节点
			for (int childVertex : node->children) {
				auto childIt = vertexToNodeIndex.find(childVertex);
				if (childIt != vertexToNodeIndex.end()) {
					int childIndex = childIt->second;
					if (childIndex >= 0 && childIndex < static_cast<int>(treeNodes.size())) {
						TreeNode* child = treeNodes[childIndex];
						node->labels.insert(child->labels.begin(), child->labels.end());
					}
				}
			}
		}
	}

	// 根据顶点ID获取TreeNode（如果需要的话）
	TreeNode* getNodeByVertex(int vertex) {
		auto it = vertexToNodeIndex.find(vertex);
		if (it != vertexToNodeIndex.end()) {
			int index = it->second;
			if (index >= 0 && index < static_cast<int>(treeNodes.size())) {
				return treeNodes[index];
			}
		}
		return nullptr;
	}

	const std::vector<int>& getEliminationOrder() const {
		return eliminationOrder;
	}

	const std::vector<TreeNode*>& getTreeNodes() const {
		return treeNodes;
	}

	double calculateMemorySizeMB() const {
		double totalSize = 0.0;

		// 基本成员变量
		totalSize += eliminationOrder.size() * sizeof(int);
		totalSize += treeNodes.size() * sizeof(TreeNode*);
		totalSize += vertexToNodeIndex.size() * sizeof(std::pair<int, int>);

		totalSize += orderIndex.size() * sizeof(int);

		// 缓存大小
		totalSize += travelFunctionCache.size() * (sizeof(uint64_t) + sizeof(PLF));
		totalSize += labelSequenceCache.size() * (sizeof(uint64_t) + sizeof(std::vector<int>));

		// 全局数据结构
		for (const auto& map : globalOutTravel) {
			totalSize += map.size() * sizeof(std::pair<int, PLF>);
			for (const auto& pair : map) {
				if (pair.second.f) {
					totalSize += pair.second.f->size() * sizeof(Segment);
				}
			}
		}

		for (const auto& map : globalInTravel) {
			totalSize += map.size() * sizeof(std::pair<int, PLF>);
			for (const auto& pair : map) {
				if (pair.second.f) {
					totalSize += pair.second.f->size() * sizeof(Segment);
				}
			}
		}

		for (const auto& map : globalOutLabels) {
			totalSize += map.size() * sizeof(std::pair<int, std::vector<int>>);
			for (const auto& pair : map) {
				totalSize += pair.second.size() * sizeof(int);
			}
		}

		for (const auto& map : globalInLabels) {
			totalSize += map.size() * sizeof(std::pair<int, std::vector<int>>);
			for (const auto& pair : map) {
				totalSize += pair.second.size() * sizeof(int);
			}
		}

		// TreeNode 对象
		for (const TreeNode* node : treeNodes) {
			if (node) {
				totalSize += sizeof(TreeNode);
				totalSize += node->bag.capacity() * sizeof(int);
				totalSize += node->labels.size() * sizeof(int);
				totalSize += node->children.capacity() * sizeof(int);  // 现在是int而不是指针

				for (const auto& pair : node->outTravelFunctions) {
					totalSize += sizeof(int) + sizeof(PLF);
					if (pair.second.f) {
						totalSize += pair.second.f->size() * sizeof(Segment);
					}
				}

				for (const auto& pair : node->inTravelFunctions) {
					totalSize += sizeof(int) + sizeof(PLF);
					if (pair.second.f) {
						totalSize += pair.second.f->size() * sizeof(Segment);
					}
				}

				for (const auto& pair : node->outLabels) {
					totalSize += sizeof(int) + sizeof(std::vector<int>);
					totalSize += pair.second.size() * sizeof(int);
				}

				for (const auto& pair : node->inLabels) {
					totalSize += sizeof(int) + sizeof(std::vector<int>);
					totalSize += pair.second.size() * sizeof(int);
				}
			}
		}

		return totalSize / (1024.0 * 1024.0);
	}

	void print() const {
		std::cout << "\n===== LP Tree Decomposition =====" << std::endl;
		std::cout << "Elimination Order: ";
		for (size_t i = 0; i < eliminationOrder.size(); i++) {
			std::cout << eliminationOrder[i] << " ";
		}
		std::cout << "\nNumber of Tree Nodes: " << treeNodes.size() << std::endl;
		std::cout << "Cache Hits: TravelFunction=" << travelFunctionCache.size()
			<< ", LabelSequence=" << labelSequenceCache.size() << std::endl;

		for (TreeNode* node : treeNodes) {
			node->print();
		}
		std::cout << "================================" << std::endl;
	}
};

#endif // TDLCR_LP_TREEDECOMPOSITION_H