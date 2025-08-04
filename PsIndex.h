#ifndef TDLCR_PS_INDEX_H
#define TDLCR_PS_INDEX_H

#include "LPTreeDecomposition.h"
#include "DFA.h"
#include <vector>
#include <map>
#include <unordered_map>
#include <set>
#include <iostream>
#include <algorithm>
#include <limits>
#include <sstream>
#include <cmath>
#include <utility>
#include <iomanip>

class PS_Index {
public:
	struct IndexEntry {
		int hub;
		std::vector<int> pid_seq;
		int next_hop;
		std::vector<int> path_labels;

		IndexEntry(int h, const std::vector<int>& pids, int hop, const std::vector<int>& labels)
			: hub(h), pid_seq(pids), next_hop(hop), path_labels(labels) {}

		std::string toString() const {
			std::ostringstream oss;
			oss << "Hub: " << hub
				<< " | Next Hop: " << next_hop
				<< " | PID Seq: [";

			for (size_t i = 0; i < pid_seq.size(); i++) {
				oss << pid_seq[i];
				if (i < pid_seq.size() - 1) oss << " ";
			}
			oss << "] | Labels: [";

			for (size_t i = 0; i < path_labels.size(); i++) {
				oss << path_labels[i];
				if (i < path_labels.size() - 1) oss << " ";
			}
			oss << "]";
			return oss.str();
		}
	};

private:
	struct GlobalParam {
		double time;
		double weight;
		GlobalParam(double t, double w) : time(t), weight(w) {}
	};

	LPTreeDecomposition& td;
	TGraph& graph;
	DFA& dfa;
	std::vector<GlobalParam> globalPool;
	std::map<std::pair<double, double>, int> paramMap;

	std::unordered_map<int, std::vector<IndexEntry>> L_out;
	std::unordered_map<int, std::vector<IndexEntry>> L_in;

	// 修正：使用顶点ID而不是指针
	std::unordered_map<int, int> vertexToNodeIndex;  // 顶点ID到TreeNode索引的映射

	double evaluatePLF(const PLF& plf, double t) const {
		if (!plf.f || plf.f->empty()) return 0.0;
		if (t <= plf.f->front().t) return plf.f->front().w;
		if (t >= plf.f->back().t) return plf.f->back().w;

		for (size_t i = 0; i < plf.f->size() - 1; i++) {
			const Segment& seg1 = (*plf.f)[i];
			const Segment& seg2 = (*plf.f)[i + 1];

			if (t >= seg1.t && t <= seg2.t) {
				double ratio = (t - seg1.t) / (seg2.t - seg1.t);
				return seg1.w + ratio * (seg2.w - seg1.w);
			}
		}

		return plf.f->back().w;
	}

public:
	double evaluatePIDSeq(const std::vector<int>& pid_seq, double time) const {
		if (pid_seq.empty()) return 0.0;

		std::vector<std::pair<double, double>> points;
		for (int pid : pid_seq) {
			if (static_cast<size_t>(pid) < globalPool.size()) {
				points.push_back(std::make_pair(globalPool[pid].time, globalPool[pid].weight));
			}
		}

		if (points.empty()) return 0.0;
		if (time <= points.front().first) return points.front().second;
		if (time >= points.back().first) return points.back().second;

		for (size_t i = 0; i < points.size() - 1; i++) {
			double t1 = points[i].first;
			double w1 = points[i].second;
			double t2 = points[i + 1].first;
			double w2 = points[i + 1].second;

			if (time >= t1 && time <= t2) {
				if (std::abs(t2 - t1) < 1e-9) return w1;  // 避免除零
				double ratio = (time - t1) / (t2 - t1);
				return w1 + ratio * (w2 - w1);
			}
		}

		return points.back().second;
	}

private:
	bool validateLabels(const std::vector<int>& labels) {
		if (labels.empty()) return false;
		dfa.reset();
		dfa.setDebugMode(false);
		bool result = dfa.validatePath(labels);
		return result;
	}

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

	// 修正：通过顶点ID获取TreeNode
	TreeNode* getTreeNodeByVertex(int vertex) {
		return td.getNodeByVertex(vertex);
	}

	std::vector<int> getLabelsFromTreeNode(TreeNode* from, TreeNode* to) {
		if (!from || !to) return std::vector<int>();

		auto outIt = from->outLabels.find(to->vertex);
		if (outIt != from->outLabels.end() && !outIt->second.empty()) {
			return outIt->second;
		}

		auto inIt = from->inLabels.find(to->vertex);
		if (inIt != from->inLabels.end() && !inIt->second.empty()) {
			return inIt->second;
		}

		auto toOutIt = to->outLabels.find(from->vertex);
		if (toOutIt != to->outLabels.end() && !toOutIt->second.empty()) {
			return toOutIt->second;
		}

		auto toInIt = to->inLabels.find(from->vertex);
		if (toInIt != to->inLabels.end() && !toInIt->second.empty()) {
			return toInIt->second;
		}

		return getOriginalEdgeLabels(from->vertex, to->vertex);
	}

	std::vector<int> getOriginalEdgeLabels(int u, int v) {
		for (int j = graph.head[u]; j != -1; j = graph.next[j]) {
			if (graph.adjv[j] == v) {
				auto labelIt = graph.label.find(j);
				if (labelIt != graph.label.end()) {
					return std::vector<int>{labelIt->second};
				}
			}
		}

		for (int j = graph.head[v]; j != -1; j = graph.next[j]) {
			if (graph.adjv[j] == u) {
				auto labelIt = graph.label.find(j);
				if (labelIt != graph.label.end()) {
					return std::vector<int>{labelIt->second};
				}
			}
		}

		return std::vector<int>();
	}

	PLF composePLF(const PLF& plf1, const PLF& plf2) {
		PLF result;
		if (!plf1.f || plf1.f->empty() || !plf2.f || plf2.f->empty()) {
			return result;
		}

		std::set<double> keyTimes;
		keyTimes.insert(0.0);
		keyTimes.insert(100.0);

		for (const Segment& seg : *plf1.f) {
			keyTimes.insert(seg.t);
		}
		for (const Segment& seg : *plf2.f) {
			keyTimes.insert(seg.t);
		}

		// 组合时间点
		for (const Segment& seg1 : *plf1.f) {
			for (const Segment& seg2 : *plf2.f) {
				double arrivalTime = seg1.t + seg1.w;
				if (arrivalTime >= 0 && arrivalTime <= 100) {
					keyTimes.insert(arrivalTime);
				}
			}
		}

		std::vector<double> times;
		for (double t : keyTimes) {
			if (t >= 0 && t <= 100) {
				times.push_back(t);
			}
		}
		std::sort(times.begin(), times.end());

		if (!result.f) {
			result.f = std::make_shared<std::vector<Segment>>();
		}

		double lastVal = -1;
		for (double t : times) {
			double time1 = evaluatePLF(plf1, t);
			double time2 = evaluatePLF(plf2, t + time1);
			double totalTime = time1 + time2;

			if (result.f->empty() || fabs(totalTime - lastVal) > 1e-6) {
				result.f->emplace_back(t, totalTime);
				lastVal = totalTime;
			}
		}

		result.simplify();
		return result;
	}

	PLF getSegmentPLF(TreeNode* from, TreeNode* to) {
		if (!from || !to) return PLF();

		auto outIt = from->outTravelFunctions.find(to->vertex);
		if (outIt != from->outTravelFunctions.end()) {
			return outIt->second;
		}

		auto inIt = from->inTravelFunctions.find(to->vertex);
		if (inIt != from->inTravelFunctions.end()) {
			return inIt->second;
		}

		auto toOutIt = to->outTravelFunctions.find(from->vertex);
		if (toOutIt != to->outTravelFunctions.end()) {
			return toOutIt->second;
		}

		auto toInIt = to->inTravelFunctions.find(from->vertex);
		if (toInIt != to->inTravelFunctions.end()) {
			return toInIt->second;
		}

		return td.getTravelFunction(from->vertex, to->vertex);
	}

	std::vector<int> convertPLFToPIDs(const PLF& plf) {
		std::vector<int> pid_seq;
		if (!plf.f || plf.f->empty()) return pid_seq;

		for (const auto& seg : *plf.f) {
			std::pair<double, double> param(seg.t, seg.w);
			auto it = paramMap.find(param);
			if (it == paramMap.end()) {
				int newId = static_cast<int>(globalPool.size());
				globalPool.push_back(GlobalParam(param.first, param.second));
				paramMap[param] = newId;
				pid_seq.push_back(newId);
			}
			else {
				pid_seq.push_back(it->second);
			}
		}
		return pid_seq;
	}

	// 修正：使用顶点ID构建路径
	void buildPathsToAllAncestors(TreeNode* startNode) {
		if (!startNode) return;

		std::vector<TreeNode*> pathToRoot;
		TreeNode* current = startNode;

		// 修正：使用顶点ID遍历到根节点
		while (current) {
			pathToRoot.push_back(current);

			// 通过parent顶点ID获取父节点
			if (current->parent != -1) {
				current = getTreeNodeByVertex(current->parent);
			}
			else {
				current = nullptr;
			}
		}

		std::vector<int> accumulatedLabels;
		PLF accumulatedPlf;
		bool firstSegment = true;

		for (size_t i = 1; i < pathToRoot.size(); i++) {
			TreeNode* ancestor = pathToRoot[i];
			TreeNode* prevNode = pathToRoot[i - 1];

			std::vector<int> segmentLabels = getLabelsFromTreeNode(prevNode, ancestor);
			PLF segmentPlf = getSegmentPLF(prevNode, ancestor);

			if (!segmentLabels.empty() && segmentPlf.f && !segmentPlf.f->empty()) {
				accumulatedLabels.insert(accumulatedLabels.end(),
					segmentLabels.begin(), segmentLabels.end());

				accumulatedLabels = simplifyLabels(accumulatedLabels);

				if (firstSegment) {
					accumulatedPlf = segmentPlf;
					firstSegment = false;
				}
				else {
					accumulatedPlf = composePLF(accumulatedPlf, segmentPlf);
				}

				bool labelsValid = validateLabels(accumulatedLabels);

				if (labelsValid) {
					int nextHop = (i == 1) ? ancestor->vertex : pathToRoot[1]->vertex;
					std::vector<int> pidSeq = convertPLFToPIDs(accumulatedPlf);

					L_out[startNode->vertex].emplace_back(ancestor->vertex, pidSeq, nextHop, accumulatedLabels);

					// 修正的反向路径构建
					std::vector<int> reverseLabels;
					PLF reversePlf;
					bool validReverse = buildCorrectReversePath(startNode, ancestor, reverseLabels, reversePlf);

					if (validReverse && validateLabels(reverseLabels)) {
						std::vector<int> reversePidSeq = convertPLFToPIDs(reversePlf);
						// 修正：L_in的next_hop应该是从hub向下的第一跳
						int reverseNextHop = (i == 1) ? startNode->vertex : pathToRoot[pathToRoot.size() - 2]->vertex;
						L_in[startNode->vertex].emplace_back(ancestor->vertex, reversePidSeq, reverseNextHop, reverseLabels);
					}
				}
			}
		}
	}

	// 修正的反向路径构建函数
	bool buildCorrectReversePath(TreeNode* descendant, TreeNode* ancestor,
		std::vector<int>& reverseLabels, PLF& reversePlf) {
		reverseLabels.clear();
		reversePlf = PLF();

		// 构建从descendant到ancestor的正向路径
		std::vector<TreeNode*> forwardPath;
		TreeNode* current = descendant;

		while (current && current != ancestor) {
			forwardPath.push_back(current);

			// 通过parent顶点ID获取父节点
			if (current->parent != -1) {
				current = getTreeNodeByVertex(current->parent);
			}
			else {
				current = nullptr;
			}
		}

		if (!current || current != ancestor) return false;
		forwardPath.push_back(ancestor);

		// 反向构建：从ancestor到descendant
		// 由于图中往返边标签相同，反向路径标签序列应该与正向相同
		bool firstSegment = true;
		for (size_t i = 0; i < forwardPath.size() - 1; i++) {
			TreeNode* from = forwardPath[i];
			TreeNode* to = forwardPath[i + 1];

			// 获取正向路径的标签和PLF
			std::vector<int> segmentLabels = getLabelsFromTreeNode(from, to);
			if (segmentLabels.empty()) return false;

			reverseLabels.insert(reverseLabels.end(), segmentLabels.begin(), segmentLabels.end());

			PLF segmentPlf = getSegmentPLF(from, to);
			if (!segmentPlf.f || segmentPlf.f->empty()) return false;

			if (firstSegment) {
				reversePlf = segmentPlf;
				firstSegment = false;
			}
			else {
				reversePlf = composePLF(reversePlf, segmentPlf);
			}
		}

		reverseLabels = simplifyLabels(reverseLabels);
		return !reverseLabels.empty();
	}

	// 清理LP树中的PLF信息，只保留标签和结构信息
	void cleanupLPTreePLF() {
		const std::vector<TreeNode*>& treeNodes = td.getTreeNodes();

		for (TreeNode* node : treeNodes) {
			// 清空PLF相关的存储
			node->outTravelFunctions.clear();
			node->inTravelFunctions.clear();
		}
	}

public:
	PS_Index(LPTreeDecomposition& treeDec, TGraph& g, DFA& automaton)
		: td(treeDec), graph(g), dfa(automaton) {
		buildIndex();
	}

	void buildIndex() {
		globalPool.clear();
		paramMap.clear();
		L_out.clear();
		L_in.clear();
		vertexToNodeIndex.clear();

		const std::vector<TreeNode*>& treeNodes = td.getTreeNodes();

		// 修正：建立顶点ID到节点索引的映射
		for (size_t i = 0; i < treeNodes.size(); i++) {
			TreeNode* node = treeNodes[i];
			if (node) {
				vertexToNodeIndex[node->vertex] = static_cast<int>(i);
			}
		}

		for (TreeNode* node : treeNodes) {
			if (node) {
				buildPathsToAllAncestors(node);
			}
		}

		// 构建完PS索引后，清理LP树中的PLF信息
		cleanupLPTreePLF();
	}

	double query(int source, int target, double departureTime) {
		auto outIt = L_out.find(source);
		auto inIt = L_in.find(target);

		if (outIt == L_out.end() || inIt == L_in.end()) {
			return std::numeric_limits<double>::max();
		}

		double minCost = std::numeric_limits<double>::max();
		const std::vector<IndexEntry>& outEntries = outIt->second;
		const std::vector<IndexEntry>& inEntries = inIt->second;

		for (const auto& outEntry : outEntries) {
			for (const auto& inEntry : inEntries) {
				if (outEntry.hub == inEntry.hub) {
					std::vector<int> fullLabels = outEntry.path_labels;
					fullLabels.insert(fullLabels.end(),
						inEntry.path_labels.begin(), inEntry.path_labels.end());

					if (validateLabels(fullLabels)) {
						double costToHub = evaluatePIDSeq(outEntry.pid_seq, departureTime);
						double arrivalTime = departureTime + costToHub;
						double costFromHub = evaluatePIDSeq(inEntry.pid_seq, arrivalTime);
						double totalCost = costToHub + costFromHub;

						if (totalCost < minCost) {
							minCost = totalCost;
						}
					}
				}
			}
		}

		return minCost;
	}

	const std::unordered_map<int, std::vector<IndexEntry>>& getLOut() const {
		return L_out;
	}

	const std::unordered_map<int, std::vector<IndexEntry>>& getLIn() const {
		return L_in;
	}

	void print() const {
		std::cout << "\n===== PS Index =====" << std::endl;
		std::cout << "Global Parameter Pool (" << globalPool.size() << " points):" << std::endl;
		for (size_t i = 0; i < std::min(globalPool.size(), size_t(10)); i++) {
			std::cout << "  " << i << ": (" << globalPool[i].time << ", " << globalPool[i].weight << ")" << std::endl;
		}
		if (globalPool.size() > 10) {
			std::cout << "  ... and " << (globalPool.size() - 10) << " more entries" << std::endl;
		}

		std::cout << "\nL_out Labels:" << std::endl;
		for (auto outIter = L_out.begin(); outIter != L_out.end(); ++outIter) {
			int v = outIter->first;
			const std::vector<IndexEntry>& entries = outIter->second;
			std::cout << "Vertex " << v << " (hubs: ";
			std::set<int> hubs;
			for (const auto& entry : entries) hubs.insert(entry.hub);
			for (int hub : hubs) std::cout << hub << " ";
			std::cout << "):" << std::endl;
			for (size_t i = 0; i < entries.size(); i++) {
				std::cout << "  " << entries[i].toString() << std::endl;
			}
		}

		std::cout << "\nL_in Labels:" << std::endl;
		for (auto inIter = L_in.begin(); inIter != L_in.end(); ++inIter) {
			int v = inIter->first;
			const std::vector<IndexEntry>& entries = inIter->second;
			std::cout << "Vertex " << v << " (hubs: ";
			std::set<int> hubs;
			for (const auto& entry : entries) hubs.insert(entry.hub);
			for (int hub : hubs) std::cout << hub << " ";
			std::cout << "):" << std::endl;
			for (size_t i = 0; i < entries.size(); i++) {
				std::cout << "  " << entries[i].toString() << std::endl;
			}
		}
		std::cout << "==================" << std::endl;
	}

	// 验证L_out和L_in的hub一致性
	void validateHubConsistency() const {
		std::cout << "\n===== Hub Consistency Check =====" << std::endl;

		for (auto outIter = L_out.begin(); outIter != L_out.end(); ++outIter) {
			int vertex = outIter->first;

			std::set<int> outHubs;
			for (const auto& entry : outIter->second) {
				outHubs.insert(entry.hub);
			}

			std::set<int> inHubs;
			auto inIter = L_in.find(vertex);
			if (inIter != L_in.end()) {
				for (const auto& entry : inIter->second) {
					inHubs.insert(entry.hub);
				}
			}

			if (outHubs != inHubs) {
				std::cout << "INCONSISTENCY for vertex " << vertex << ":" << std::endl;
				std::cout << "  L_out hubs: {";
				for (int hub : outHubs) std::cout << hub << " ";
				std::cout << "}" << std::endl;
				std::cout << "  L_in hubs:  {";
				for (int hub : inHubs) std::cout << hub << " ";
				std::cout << "}" << std::endl;
			}
			else {
				std::cout << "Vertex " << vertex << " - hubs consistent" << std::endl;
			}
		}
		std::cout << "=================================" << std::endl;
	}

	double calculateMemorySizeMB() const {
		double totalSize = 0.0;

		// globalPool
		totalSize += globalPool.size() * sizeof(GlobalParam);

		// paramMap
		totalSize += paramMap.size() * sizeof(std::pair<std::pair<double, double>, int>);

		// L_out
		totalSize += L_out.size() * sizeof(std::pair<int, std::vector<IndexEntry>>);
		for (const auto& pair : L_out) {
			totalSize += pair.second.size() * sizeof(IndexEntry);
			for (const auto& entry : pair.second) {
				totalSize += entry.pid_seq.size() * sizeof(int);
				totalSize += entry.path_labels.size() * sizeof(int);
			}
		}

		// L_in
		totalSize += L_in.size() * sizeof(std::pair<int, std::vector<IndexEntry>>);
		for (const auto& pair : L_in) {
			totalSize += pair.second.size() * sizeof(IndexEntry);
			for (const auto& entry : pair.second) {
				totalSize += entry.pid_seq.size() * sizeof(int);
				totalSize += entry.path_labels.size() * sizeof(int);
			}
		}

		// vertexToNodeIndex
		totalSize += vertexToNodeIndex.size() * sizeof(std::pair<int, int>);

		// 基本对象大小
		totalSize += sizeof(PS_Index);

		// 转换为 MB
		return totalSize / (1024.0 * 1024.0);
	}

	void printMemoryInfo() const {
		double memoryMB = calculateMemorySizeMB();
		std::cout << "\n===== PS Index Memory Info =====" << std::endl;
		std::cout << "Total Memory Usage: " << std::fixed << std::setprecision(3) << memoryMB << " MB" << std::endl;
		std::cout << "Global Pool Size: " << globalPool.size() << " parameters" << std::endl;
		std::cout << "L_out Entries: " << L_out.size() << " vertices" << std::endl;
		std::cout << "L_in Entries: " << L_in.size() << " vertices" << std::endl;

		// 统计总的索引条目数
		size_t totalOutEntries = 0, totalInEntries = 0;
		for (const auto& pair : L_out) {
			totalOutEntries += pair.second.size();
		}
		for (const auto& pair : L_in) {
			totalInEntries += pair.second.size();
		}

		std::cout << "Total L_out Index Entries: " << totalOutEntries << std::endl;
		std::cout << "Total L_in Index Entries: " << totalInEntries << std::endl;
		std::cout << "=================================" << std::endl;
	}
};

#endif // TDLCR_PS_INDEX_H