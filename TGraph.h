#ifndef TDLCR_TGRAPH_H
#define TDLCR_TGRAPH_H

#include <memory>
#include <iostream>
#include <vector>
#include<algorithm>
#include <string>
#include <cstring>
#include <fstream>
#include <unordered_map>
#include <unordered_set>
#include <algorithm>
#include <queue>
#include <cmath>
#include <cassert>
#include "PLF.h"
#include "Segment.h"
#include "misc.h"
#include "selfhash.h"

using namespace std;

struct TGraph {
	unsigned long n, m;
	int mCnt;
	std::vector<int> id, head, next, adjv, turnpoint;
	std::vector<int> rhead, rnext, radjv;
	std::vector<PLF> weights;
	std::unordered_map<int, int> label;

	// 新增：顶点状态标记，true表示顶点已被消除
	std::vector<bool> eliminated;

	// 新增：动态边管理
	std::vector<bool> edgeValid;  // 标记边是否有效

	// 新增：可重用的边索引队列
	std::queue<int> freeEdgeIndices;

	// 新增：实际使用的边数统计
	int activeEdgeCount;

	TGraph() {
		n = 0;
		m = 0;
		mCnt = 0;
		activeEdgeCount = 0;
	}

	~TGraph() {
		head.clear();
		id.clear();
		next.clear();
		adjv.clear();
		rhead.clear();
		rnext.clear();
		radjv.clear();
		weights.clear();
		turnpoint.clear();
		eliminated.clear();
		edgeValid.clear();
		label.clear();
		while (!freeEdgeIndices.empty()) {
			freeEdgeIndices.pop();
		}
	}

	void init(unsigned long _n, unsigned long _m) {
		this->n = _n;
		// 预留更多空间，但不会过度分配
		unsigned long reserveSize = std::max(_m * 10, static_cast<unsigned long>(100000));
		this->m = reserveSize;

		head = std::vector<int>(n, -1);
		id = std::vector<int>(n, -1);
		next = std::vector<int>(reserveSize, -1);
		adjv = std::vector<int>(reserveSize, -1);
		rhead = std::vector<int>(n, -1);
		rnext = std::vector<int>(reserveSize, -1);
		radjv = std::vector<int>(reserveSize, -1);
		turnpoint = std::vector<int>(reserveSize, -1);
		weights = std::vector<PLF>(reserveSize);
		eliminated = std::vector<bool>(n, false);
		edgeValid = std::vector<bool>(reserveSize, false);

		std::cout << "Graph initialized with " << n << " vertices and reserve space for " << reserveSize << " edges" << std::endl;
	}

	// 获取一个可用的边索引
	int getAvailableEdgeIndex() {
		if (!freeEdgeIndices.empty()) {
			int index = freeEdgeIndices.front();
			freeEdgeIndices.pop();
			return index;
		}

		if (mCnt >= static_cast<int>(m)) {
			std::cout << "Error: No more edge slots available! mCnt=" << mCnt << ", m=" << m
				<< ", active edges=" << activeEdgeCount << std::endl;
			return -1;
		}

		return mCnt++;
	}

	void readGraph(const std::string& path) {
		std::ifstream in(path);
		if (!in.is_open()) {
			std::cout << "Error opening file: " << path << std::endl;
			return;
		}
		assert(in.is_open());
		unsigned int n, m;
		in >> n >> m;
		init(n, m);
		int vs, vt, weight_piece_num;
		int lab;
		while (in >> vs >> vt >> weight_piece_num) {
			auto f = std::make_shared<std::vector<Segment>>(weight_piece_num);
			double t, w;
			for (int i = 0; i < weight_piece_num; i++) {
				in >> t >> w;
				(*f)[i] = { t, w, INTV_CNTED };
			}
			in >> lab;
			addEdge(vs, vt, f, lab, weight_piece_num);
		}
	}

	void addEdge(int s, int t, std::shared_ptr<std::vector<Segment>>& f, int lab, int num) {
		int edgeIndex = getAvailableEdgeIndex();
		if (edgeIndex == -1) return;

		adjv[edgeIndex] = t;
		next[edgeIndex] = head[s];
		head[s] = edgeIndex;
		weights[edgeIndex].f = f;
		label[edgeIndex] = lab;
		turnpoint[edgeIndex] = num;
		edgeValid[edgeIndex] = true;

		radjv[edgeIndex] = s;
		rnext[edgeIndex] = rhead[t];
		rhead[t] = edgeIndex;

		activeEdgeCount++;
	}

	// 新增：添加边的重载版本，接受PLF对象
	void addEdge(int s, int t, const PLF& plf, int lab) {
		int edgeIndex = getAvailableEdgeIndex();
		if (edgeIndex == -1) return;

		adjv[edgeIndex] = t;
		next[edgeIndex] = head[s];
		head[s] = edgeIndex;
		weights[edgeIndex] = plf;
		label[edgeIndex] = lab;
		turnpoint[edgeIndex] = plf.f ? static_cast<int>(plf.f->size()) : 0;
		edgeValid[edgeIndex] = true;

		radjv[edgeIndex] = s;
		rnext[edgeIndex] = rhead[t];
		rhead[t] = edgeIndex;

		activeEdgeCount++;
	}

	// 新增：获取顶点的有效邻居
	std::vector<int> getValidNeighbors(int v) const {
		std::vector<int> neighbors;
		if (v < 0 || v >= static_cast<int>(n) || eliminated[v]) return neighbors;

		std::unordered_set<int> neighborSet; // 用于去重

		// 检查出边
		for (int j = head[v]; j != -1; j = next[j]) {
			if (j < static_cast<int>(edgeValid.size()) && edgeValid[j] &&
				adjv[j] >= 0 && adjv[j] < static_cast<int>(n) && !eliminated[adjv[j]]) {
				neighborSet.insert(adjv[j]);
			}
		}

		// 检查入边
		for (int j = rhead[v]; j != -1; j = rnext[j]) {
			if (j < static_cast<int>(edgeValid.size()) && edgeValid[j] &&
				radjv[j] >= 0 && radjv[j] < static_cast<int>(n) && !eliminated[radjv[j]]) {
				neighborSet.insert(radjv[j]);
			}
		}

		neighbors.reserve(neighborSet.size());
		for (int neighbor : neighborSet) {
			neighbors.push_back(neighbor);
		}

		return neighbors;
	}

	// 新增：检查两个顶点之间是否存在有效边
	bool hasValidEdge(int u, int v) const {
		if (u < 0 || u >= static_cast<int>(n) || v < 0 || v >= static_cast<int>(n) ||
			eliminated[u] || eliminated[v]) return false;

		// 检查u到v的边
		for (int j = head[u]; j != -1; j = next[j]) {
			if (j < static_cast<int>(edgeValid.size()) && edgeValid[j] && adjv[j] == v) {
				return true;
			}
		}

		// 检查v到u的边
		for (int j = head[v]; j != -1; j = next[j]) {
			if (j < static_cast<int>(edgeValid.size()) && edgeValid[j] && adjv[j] == u) {
				return true;
			}
		}

		return false;
	}

	// 修改：消除顶点时回收边索引
	void eliminateVertex(int v) {
		if (v < 0 || v >= static_cast<int>(n)) return;

		eliminated[v] = true;

		// 回收所有相关的出边索引
		for (int j = head[v]; j != -1; j = next[j]) {
			if (j < static_cast<int>(edgeValid.size()) && edgeValid[j]) {
				edgeValid[j] = false;
				freeEdgeIndices.push(j);
				activeEdgeCount--;
			}
		}

		// 回收所有相关的入边索引
		for (int j = rhead[v]; j != -1; j = rnext[j]) {
			if (j < static_cast<int>(edgeValid.size()) && edgeValid[j]) {
				edgeValid[j] = false;
				freeEdgeIndices.push(j);
				activeEdgeCount--;
			}
		}

		// 更新头指针（虽然不严格必要，但有助于调试）
		head[v] = -1;
		rhead[v] = -1;
	}

	void printGraph() const {
		std::cout << "Graph Information:" << std::endl;
		std::cout << "Number of vertices: " << n << std::endl;
		std::cout << "Reserved edge slots: " << m << std::endl;
		std::cout << "Current mCnt: " << mCnt << std::endl;
		std::cout << "Active edges: " << activeEdgeCount << std::endl;
		std::cout << "Free edge slots: " << freeEdgeIndices.size() << std::endl;

		std::cout << "\nEdges and Weights:" << std::endl;
		for (unsigned long i = 0; i < n; ++i) {
			if (eliminated[i]) continue;
			std::cout << "Vertex " << i << " edges:" << std::endl;
			for (int j = head[i]; j != -1; j = next[j]) {
				if (j >= static_cast<int>(edgeValid.size()) || !edgeValid[j]) continue;
				std::cout << "  -> " << adjv[j] << " with label " << label.at(j) << " and weights:";
				if (weights[j].f) {
					for (auto it = weights[j].f->begin(); it != weights[j].f->end(); ++it) {
						std::cout << "(" << (*it).t << "," << (*it).w << ")";
					}
				}
				std::cout << std::endl;
			}
		}
	}

	void getvertexorder(std::vector<int>& order) {
		std::vector<int> turnCount(n, 0);
		std::vector<int> degree(n, 0);
		std::vector<double> similarity(n, 0.0);

		for (int i = 0; i < static_cast<int>(n); i++) {
			if (eliminated[i]) continue;

			int timevex = 0;
			std::unordered_map<int, int> labelCount;

			for (int j = head[i]; j != -1; j = next[j]) {
				if (j >= static_cast<int>(edgeValid.size()) || !edgeValid[j] ||
					adjv[j] < 0 || adjv[j] >= static_cast<int>(n) || eliminated[adjv[j]]) continue;
				degree[i]++;
				timevex += (turnpoint[j] - 1);
				auto labelIt = label.find(j);
				if (labelIt != label.end()) {
					labelCount[labelIt->second]++;
				}
			}

			for (int j = rhead[i]; j != -1; j = rnext[j]) {
				if (j >= static_cast<int>(edgeValid.size()) || !edgeValid[j] ||
					radjv[j] < 0 || radjv[j] >= static_cast<int>(n) || eliminated[radjv[j]]) continue;
				degree[i]++;
				timevex += (turnpoint[j] - 1);
				auto labelIt = label.find(j);
				if (labelIt != label.end()) {
					labelCount[labelIt->second]++;
				}
			}

			turnCount[i] = timevex;

			if (degree[i] > 0) {
				int maxCount = 0;
				for (const auto& pair : labelCount) {
					if (pair.second > maxCount) {
						maxCount = pair.second;
					}
				}
				similarity[i] = static_cast<double>(maxCount) / degree[i];
			}
		}

		order.clear();
		for (int i = 0; i < static_cast<int>(n); i++) {
			if (!eliminated[i]) {
				order.push_back(i);
			}
		}

		std::sort(order.begin(), order.end(), [&](int a, int b) {
			if (degree[a] != degree[b]) {
				return degree[a] < degree[b];
			}
			if (std::abs(similarity[a] - similarity[b]) > 1e-9) {
				return similarity[a] > similarity[b];
			}
			if (turnCount[a] != turnCount[b]) {
				return turnCount[a] < turnCount[b];
			}
			return a < b;
		});
	}

	// 新增：获取图的统计信息
	void printStatistics() const {
		std::cout << "\n===== Graph Statistics =====" << std::endl;
		std::cout << "Vertices: " << n << std::endl;
		std::cout << "Reserved edge slots: " << m << std::endl;
		std::cout << "Used edge slots (mCnt): " << mCnt << std::endl;
		std::cout << "Active edges: " << activeEdgeCount << std::endl;
		std::cout << "Free edge slots: " << freeEdgeIndices.size() << std::endl;
		if (m > 0) {
			std::cout << "Memory utilization: " << (static_cast<double>(activeEdgeCount) / m * 100) << "%" << std::endl;
		}

		int eliminatedCount = 0;
		for (bool elim : eliminated) {
			if (elim) eliminatedCount++;
		}
		std::cout << "Eliminated vertices: " << eliminatedCount << std::endl;
		std::cout << "=============================" << std::endl;
	}
};

#endif