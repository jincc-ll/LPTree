#ifndef TDLCR_DFA_H
#define TDLCR_DFA_H

#include <set>
#include <vector>
#include <iostream>
#include <algorithm>

class DFA {
private:
	std::set<int> visitedLabels;  // 记录已经访问过的标签
	bool debugMode;

public:
	DFA(bool debug = false) : debugMode(debug) {}

	void reset() {
		visitedLabels.clear();
	}

	void setDebugMode(bool debug) {
		debugMode = debug;
	}

	std::vector<int> simplifyRepeats(const std::vector<int>& labels) {
		if (labels.empty()) return labels;

		std::vector<int> simplified;
		simplified.push_back(labels[0]);

		for (size_t i = 1; i < labels.size(); i++) {
			if (labels[i] != labels[i - 1]) {
				simplified.push_back(labels[i]);
			}
		}

		if (debugMode && simplified.size() != labels.size()) {
			std::cout << "    Simplified from [";
			for (size_t i = 0; i < labels.size(); i++) {
				std::cout << labels[i];
				if (i < labels.size() - 1) std::cout << " ";
			}
			std::cout << "] to [";
			for (size_t i = 0; i < simplified.size(); i++) {
				std::cout << simplified[i];
				if (i < simplified.size() - 1) std::cout << " ";
			}
			std::cout << "]" << std::endl;
		}

		return simplified;
	}

	std::string getVisitedLabelsString() const {
		std::string result = "{";
		bool first = true;
		for (int label : visitedLabels) {
			if (!first) result += ",";
			result += std::to_string(label);
			first = false;
		}
		result += "}";
		return result;
	}

	bool transition(int label) {
		if (debugMode) {
			std::cout << "    DFA: visited=" << getVisitedLabelsString()
				<< " + " << label;
		}

		// 检查这个标签是否已经访问过
		if (visitedLabels.find(label) != visitedLabels.end()) {
			if (debugMode) {
				std::cout << " -> INVALID (label " << label << " already visited)" << std::endl;
			}
			return false;
		}

		// 添加到已访问标签集合
		visitedLabels.insert(label);

		if (debugMode) {
			std::cout << " -> OK, visited=" << getVisitedLabelsString() << std::endl;
		}

		return true;
	}

	bool validatePath(const std::vector<int>& path_labels) {
		if (debugMode) {
			std::cout << "    DFA validating path: [";
			for (size_t i = 0; i < path_labels.size(); i++) {
				std::cout << path_labels[i];
				if (i < path_labels.size() - 1) std::cout << " ";
			}
			std::cout << "]" << std::endl;
		}

		if (path_labels.empty()) {
			if (debugMode) std::cout << "    Empty path - invalid" << std::endl;
			return false;
		}

		std::vector<int> simplified = simplifyRepeats(path_labels);
		reset();

		for (size_t i = 0; i < simplified.size(); i++) {
			if (!transition(simplified[i])) {
				if (debugMode) {
					std::cout << "    DFA validation failed at position " << i
						<< " with label " << simplified[i] << std::endl;
				}
				return false;
			}
		}

		if (debugMode) {
			std::cout << "    DFA validation successful, visited labels: "
				<< getVisitedLabelsString() << std::endl;
		}
		return true;
	}

	// 获取当前已访问的标签集合（用于调试）
	const std::set<int>& getVisitedLabels() const {
		return visitedLabels;
	}

	// 检查特定标签是否已被访问
	bool isLabelVisited(int label) const {
		return visitedLabels.find(label) != visitedLabels.end();
	}
};

#endif // TDLCR_DFA_H