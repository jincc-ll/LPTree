#include "Regex2MinDFA.h"
#include<bits/stdc++.h>
#include<unordered_map>
using namespace std;
#define eps 1e-8
#define showstat
#define INF 0x3f3f3f3f
typedef pair<double, int> DI;
typedef pair<int, int> II;

// 添加PLF相关结构
struct Segment {
	double t, w;
	int flag;
	Segment() : t(0), w(0), flag(0) {}
	Segment(double time, double weight, int f = 0) : t(time), w(weight), flag(f) {}
};

struct PLF {
	std::shared_ptr<std::vector<Segment>> f;

	PLF() {
		f = std::make_shared<std::vector<Segment>>();
	}

	void simplify() {
		if (!f || f->empty()) return;

		std::vector<Segment> simplified;
		simplified.push_back((*f)[0]);

		for (size_t i = 1; i < f->size(); i++) {
			if (std::abs((*f)[i].t - simplified.back().t) > 1e-9 ||
				std::abs((*f)[i].w - simplified.back().w) > 1e-9) {
				simplified.push_back((*f)[i]);
			}
		}

		f = std::make_shared<std::vector<Segment>>(simplified);
	}
};

// PS索引结构
struct IndexEntry {
	int hub;
	std::vector<int> pid_seq;
	int next_hop;
	std::vector<int> path_labels;

	IndexEntry(int h, const std::vector<int>& pids, int hop, const std::vector<int>& labels)
		: hub(h), pid_seq(pids), next_hop(hop), path_labels(labels) {}
};

struct GlobalParam {
	double time;
	double weight;
	GlobalParam(double t, double w) : time(t), weight(w) {}
};

typedef struct uiid {
	int z[MAX_es][MAX_es];
	PLF plf[MAX_es][MAX_es];  // 添加PLF存储
	std::vector<int> labels[MAX_es][MAX_es];  // 添加标签序列存储
	uiid() {
		memset(z, INF, sizeof(z));
	}
}UIID;

typedef pair<int, UIID> IV;
const int MAX_V = 6262106;
int N, M;
long long hopsize, npathConcat;
int optw = INF;
int treeheight = 0, treewidth = 0;
double treeavgheight = 0;

typedef struct node {
	int level;
	int ran;
	int parent;
	vector<int> children;
	vector<int> X;
	// 添加LP相关存储
	std::unordered_map<int, PLF> outTravelFunctions;
	std::unordered_map<int, PLF> inTravelFunctions;
	std::unordered_map<int, std::vector<int>> outLabels;
	std::unordered_map<int, std::vector<int>> inLabels;
	std::set<int> nodeLabels;
};

node T[MAX_V];
vector<IV> L1[MAX_V], L2[MAX_V];
vector<int> L1maxw[MAX_V], L2maxw[MAX_V];
int root = -1;
unordered_map<int, UIID> adj[MAX_V];
unordered_map<int, int> adjo[MAX_V], adjT[MAX_V];
typedef unordered_map<int, int> HID;
typedef unordered_map<int, HID> HIID;
HIID char2mat[27];
DFA minDfa;
int DFAq0 = 0;

// 添加PS索引相关变量
std::vector<GlobalParam> globalPool;
std::map<std::pair<double, double>, int> paramMap;
std::unordered_map<int, std::vector<IndexEntry>> L_out;
std::unordered_map<int, std::vector<IndexEntry>> L_in;

// LP相关函数
double evaluatePLF(const PLF& plf, double t) {
	if (!plf.f || plf.f->empty()) return 0.0;
	if (t <= plf.f->front().t) return plf.f->front().w;
	if (t >= plf.f->back().t) return plf.f->back().w;

	for (size_t i = 0; i < plf.f->size() - 1; i++) {
		const Segment& seg1 = (*plf.f)[i];
		const Segment& seg2 = (*plf.f)[i + 1];

		if (t >= seg1.t && t <= seg2.t) {
			if (std::abs(seg2.t - seg1.t) < 1e-9) return seg1.w;
			double ratio = (t - seg1.t) / (seg2.t - seg1.t);
			return seg1.w + ratio * (seg2.w - seg1.w);
		}
	}

	return plf.f->back().w;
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

double evaluatePIDSeq(const std::vector<int>& pid_seq, double time) {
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
			if (std::abs(t2 - t1) < 1e-9) return w1;
			double ratio = (time - t1) / (t2 - t1);
			return w1 + ratio * (w2 - w1);
		}
	}

	return points.back().second;
}

bool validateLabels(const std::vector<int>& labels) {
	if (labels.empty()) return false;

	// 使用现有的DFA验证
	int currentState = DFAq0;
	for (int label : labels) {
		if (label >= 0 && label < 26) {
			char c = 'a' + label;
			bool found = false;
			for (int j = 0; j < 100; j++) {
				if (minDfaStates[currentState].Edges[j].input == c) {
					currentState = minDfaStates[currentState].Edges[j].Trans;
					found = true;
					break;
				}
			}
			if (!found) return false;
		}
	}

	return minDfaStates[currentState].isEnd;
}

void Reg2minDFA(string str1) {
	string oristr = "";
	for (int i = 0; i < str1.size(); i++) {
		if (str1[i] == ' ')
			continue;
		if (str1[i] >= 'A' && str1[i] <= 'D') {
			int cat2 = str1[i + 1] - '0';
			cat2 = (cat2 > 5) ? 5 : cat2;
			char l = (str1[i] - 'A') * 5 + cat2 - 1 + 'a';
			oristr += l;
			i++;
		}
		else
			oristr += str1[i];
	}
	string str = infixToSuffix(oristr);
	int i, j;
	for (i = 0; i < MAX_NS; i++) {
		NfaStates[i].index = i;
		NfaStates[i].input = '#';
		NfaStates[i].chTrans = -1;
	}
	for (i = 0; i < MAX_NS; i++) {
		DfaStates[i].index = i;
		DfaStates[i].isEnd = false;
		for (j = 0; j < 100; j++) {
			DfaStates[i].Edges[j].input = '#';
			DfaStates[i].Edges[j].Trans = -1;
		}
	}
	for (i = 0; i < MAX_NS; i++) {
		minDfaStates[i].index = i;
		minDfaStates[i].isEnd = false;
		for (int j = 0; j < 100; j++)
		{
			minDfaStates[i].Edges[j].input = '#';
			minDfaStates[i].Edges[j].Trans = -1;
		}
	}

	NFA n = strToNfa(str);
	DFA d = nfaToDfa(n, str);
	minDfa = minDFA(d);
	printMinDFA(minDfa);
	string teststr = "bbbpppppp";
	printf("%s: %d DFA states\n", oristr.c_str(), minDfaStateNum);
	printf("%s test:%d\n", teststr.c_str(), indicator(minDfa, teststr));
}

vector<int> order;
bool flag[MAX_V];
bool cmp(const int &a, const int &b) {
	return T[a].ran > T[b].ran;
}

vector<int> ordergen;
int del[MAX_V];
double update(int v) {
	return 1000 * adjo[v].size() + del[v];
}
typedef pair<II, int> III;

void genorder(string filename, bool writeflag) {
	priority_queue<II, vector<II>, greater<II> > degque;
	for (int i = 0; i < N; i++)
		degque.push(II(update(i), i));
	int iter = -1, totnewedge = 0;
	while (!degque.empty()) {
		II ii = degque.top();
		degque.pop();
		int v = ii.second;
		if (flag[v])
			continue;
		double prio = update(v);
		if (prio > degque.top().first) {
			degque.push(II(prio, v));
			continue;
		}
		iter += 1;
		flag[v] = 1;
		ordergen.push_back(v);
		T[v].ran = iter;
		unordered_map<int, int>::iterator it;
		vector<int> nei;
		for (it = adjo[v].begin(); it != adjo[v].end(); it++)
			if (!flag[it->first])
				nei.push_back(it->first);
		int lenX = nei.size();
		for (int j = 0; j < lenX; j++) {
			int u = nei[j];
			for (int k = j + 1; k < lenX; k++) {
				int w = nei[k];
				if (adjo[u].count(w) == 0) {
					adjo[u][w] = 1;
					adjo[w][u] = 1;
					totnewedge += 1;
				}
			}
			del[u]++;
		}
	}
	if (writeflag) {
		FILE *fp_order = fopen(filename.c_str(), "w");
		for (int i = 0; i < N; i++) {
			fprintf(fp_order, "%d\n", T[i].ran);
		}
		fclose(fp_order);
	}
}

// 修改的PCSPJoin函数，添加PLF和标签处理
void PCSPJoin(UIID &P1, UIID &P2, UIID &res) {
	for (int q1 = 0; q1 < MAX_es; q1++) {
		for (int q1_ = 0; q1_ < MAX_es; q1_++) {
			if (P1.z[q1][q1_] != INF) {
				for (int q2_ = 0; q2_ < MAX_es; q2_++) {
					if (P2.z[q1_][q2_] != INF) {
						int newCost = P1.z[q1][q1_] + P2.z[q1_][q2_];
						if (newCost < res.z[q1][q2_]) {
							res.z[q1][q2_] = newCost;

							// 组合PLF
							res.plf[q1][q2_] = composePLF(P1.plf[q1][q1_], P2.plf[q1_][q2_]);

							// 组合标签
							std::vector<int> combinedLabels = P1.labels[q1][q1_];
							combinedLabels.insert(combinedLabels.end(),
								P2.labels[q1_][q2_].begin(),
								P2.labels[q1_][q2_].end());
							res.labels[q1][q2_] = simplifyLabels(combinedLabels);
						}
					}
				}
			}
		}
	}
}

int descnt[MAX_V];

void treedec() {
	for (int i = 0; i < N; i++) {
		int v = ordergen[i];
		if (i % 100000 == 0)
			printf("%d\n", i);
		unordered_map<int, int>::iterator it;
		for (it = adjT[v].begin(); it != adjT[v].end(); it++)
			T[v].X.push_back(it->first);
		int lenX = T[v].X.size();

		// 收集节点标签
		std::set<int> nodeLabels;
		for (int j = 0; j < lenX; j++) {
			int u = T[v].X[j];
			// 从边标签中收集
			auto adjIt = adj[v].find(u);
			if (adjIt != adj[v].end()) {
				for (int q1 = 0; q1 < MAX_es; q1++) {
					for (int q2 = 0; q2 < MAX_es; q2++) {
						if (!adjIt->second.labels[q1][q2].empty()) {
							nodeLabels.insert(adjIt->second.labels[q1][q2].begin(),
								adjIt->second.labels[q1][q2].end());
						}
					}
				}
			}
		}
		T[v].nodeLabels = nodeLabels;

		for (int j = 0; j < lenX; j++) {
			int u = T[v].X[j];
			for (int k = j + 1; k < lenX; k++) {
				int w = T[v].X[k];
				if (T[u].ran < T[w].ran) {
					if (adjT[u].count(w) == 0)
						adjT[u][w] = 1;
					PCSPJoin(adj[u][v], adj[v][w], adj[u][w]);
					PCSPJoin(adj[w][v], adj[v][u], adj[w][u]);
				}
				else {
					if (adjT[w].count(u) == 0)
						adjT[w][u] = 1;
					PCSPJoin(adj[u][v], adj[v][w], adj[u][w]);
					PCSPJoin(adj[w][v], adj[v][u], adj[w][u]);
				}
			}
		}
	}

	for (int i = 0; i < ordergen.size(); i++) {
		int v = ordergen[i];
		sort(T[v].X.begin(), T[v].X.end(), cmp);
		int lenx = T[v].X.size();
		if (lenx != 0)
			T[v].parent = T[v].X[lenx - 1];
		else
			T[v].parent = MAX_V;
		T[v].X.push_back(v);
		treewidth = max(treewidth, lenx + 1);
		if (T[v].parent == MAX_V) {
			root = v;
			break;
		}
		T[T[v].parent].children.push_back(v);
		descnt[v]++;
		descnt[T[v].parent] += descnt[v];
	}
	for (int i = 0; i < N; i++) {
		adjo[i].clear();
		adjT[i].clear();
	}
}

// 添加PS索引构建函数
void buildPathsToAllAncestors(int startNode) {
	std::vector<int> pathToRoot;
	int current = startNode;

	// 构建到根的路径
	while (current != MAX_V) {
		pathToRoot.push_back(current);
		current = T[current].parent;
	}

	std::vector<int> accumulatedLabels;
	PLF accumulatedPlf;
	bool firstSegment = true;

	for (size_t i = 1; i < pathToRoot.size(); i++) {
		int ancestor = pathToRoot[i];
		int prevNode = pathToRoot[i - 1];

		// 从adj中获取PLF和标签
		auto adjIt = adj[prevNode].find(ancestor);
		if (adjIt != adj[prevNode].end()) {
			// 找到最佳状态转换
			PLF segmentPlf;
			std::vector<int> segmentLabels;

			for (int q1 = 0; q1 < MAX_es; q1++) {
				for (int q2 = 0; q2 < MAX_es; q2++) {
					if (adjIt->second.z[q1][q2] != INF) {
						segmentPlf = adjIt->second.plf[q1][q2];
						segmentLabels = adjIt->second.labels[q1][q2];
						break;
					}
				}
				if (!segmentLabels.empty()) break;
			}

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
					int nextHop = (i == 1) ? ancestor : pathToRoot[1];
					std::vector<int> pidSeq = convertPLFToPIDs(accumulatedPlf);

					L_out[startNode].emplace_back(ancestor, pidSeq, nextHop, accumulatedLabels);
					L_in[startNode].emplace_back(ancestor, pidSeq, nextHop, accumulatedLabels);
				}
			}
		}
	}
}

void buildPSIndex() {
	globalPool.clear();
	paramMap.clear();
	L_out.clear();
	L_in.clear();

	printf("Building PS Index...\n");
	for (int v = 0; v < N; v++) {
		if (v % 10000 == 0) {
			printf("Processing vertex %d/%d\n", v, N);
		}
		buildPathsToAllAncestors(v);
	}

	printf("PS Index built. Global pool size: %zu\n", globalPool.size());
}

// PS索引查询函数
double queryPS(int source, int target, double departureTime) {
	auto outIt = L_out.find(source);
	auto inIt = L_in.find(target);

	if (outIt == L_out.end() || inIt == L_in.end()) {
		return INF;
	}

	double minCost = INF;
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

	return (minCost == INF) ? -1 : minCost;
}

queue<int> bfs, bfssave;
long long indexsize, pindexsize;
vector<int> ancarray[MAX_V];

void generateLabel4v(int v) {
	vector<int> anc;
	int u1 = v;
	while (T[u1].parent != MAX_V) {
		anc.push_back(T[u1].parent);
		u1 = T[u1].parent;
	}
	int lenanc = anc.size();
	treeavgheight += (double)lenanc;
	treeheight = max(treeheight, lenanc + 1);
	for (int i = 0; i < lenanc; i++) {
		int u = anc[anc.size() - 1 - i];
		int lenx = T[v].X.size();
		UIID res1 = adj[v][u], res2 = adj[u][v];
		for (int j = 0; j < lenx; j++) {
			int w = T[v].X[j];
			if (w == v || w == u) {
				if (w == u)
					ancarray[v].push_back(i);
				continue;
			}
			if (T[w].ran <= T[u].ran) {
				PCSPJoin(adj[v][w], L1[w][i].second, res1);
				PCSPJoin(L2[w][i].second, adj[w][v], res2);
			}
			else {
				PCSPJoin(adj[v][w], L2[u][ancarray[v][j]].second, res1);
				PCSPJoin(L1[u][ancarray[v][j]].second, adj[w][v], res2);
			}
		}
		L1[v].push_back(IV(u, res1));
		L2[v].push_back(IV(u, res2));
	}
	UIID tmpv;
	L1[v].push_back(IV(v, tmpv));
	L2[v].push_back(IV(v, tmpv));
	ancarray[v].push_back(anc.size());
}

double maxlabelsize, avglabelsize;

void labeling() {
	bfs.push(root);
	int iter = 0;
	while (!bfs.empty()) {
		int v = bfs.front();
		bfs.pop();
		generateLabel4v(v);
		for (int i = 0; i < T[v].children.size(); i++) {
			bfs.push(T[v].children[i]);
		}
		if (iter % 100000 == 0)
			printf("%d %d\n", iter, treeheight);
		iter += 1;
	}
	printf("Extract Two Sets\n");
	for (int i = 0; i <= N; i++) {
		for (int j = 0; j < L1[i].size(); j++) {
			double PL1labelsize = 0;
			int maxw = INF;
			for (int q_ = 0; q_ < MAX_es; q_++) {
				if (finalFlag[q_]) {
					int d1 = L1[i][j].second.z[DFAq0][q_];
					if (d1 != INF) {
						maxw = min(maxw, d1);
						PL1labelsize++;
					}
				}
			}
			L1maxw[i].push_back(maxw);
			maxlabelsize = max(maxlabelsize, (double)PL1labelsize);
			avglabelsize += PL1labelsize / 2;
		}
		for (int j = 0; j < L2[i].size(); j++) {
			double PL2labelsize = 0;
			int maxw = INF;
			for (int q_ = 0; q_ < MAX_es; q_++) {
				if (finalFlag[q_]) {
					int d1 = L2[i][j].second.z[DFAq0][q_];
					if (d1 != INF) {
						maxw = min(maxw, d1);
						PL2labelsize++;
					}
				}
			}
			L2maxw[i].push_back(maxw);
			maxlabelsize = max(maxlabelsize, (double)PL2labelsize);
			avglabelsize += PL2labelsize / 2;
		}
	}

	// 在labeling完成后构建PS索引
	printf("Building PS Index after labeling...\n");
	buildPSIndex();
}

// 其余函数保持不变...
vector<int> flagHs[30][MAX_V], flagHt[30][MAX_V];
int map2sep[MAX_V];

void sepPrune(int top, int i4H) {
	map2sep[top] = i4H;
	vector<int> TX = T[top].X;
	queue<int> bfsdesc;
	int v = top;
	for (int i = 0; i < T[v].children.size(); i++)
		bfsdesc.push(T[v].children[i]);
	while (!bfsdesc.empty()) {
		int v = bfsdesc.front();
		bfsdesc.pop();
		for (int i = 0; i < T[v].children.size(); i++) {
			bfsdesc.push(T[v].children[i]);
		}
		for (int i = 0; i + 1 < ancarray[top].size(); i++)
			flagHs[i4H][v].push_back(0);
		for (int i = 0; i + 1 < ancarray[top].size(); i++) {
			int indh = ancarray[top][i];
			int h = L1[top][indh].first;
			bool pruneflagh = true;
			bool forpruneflag = false;
			for (int q = 0; q < MAX_es; q++) {
				int dis = L1[v][indh].second.z[DFAq0][q];
				if (dis != INF) {
					bool conditionflagq = false;
					forpruneflag = true;
					for (int j = 0; j + 1 < ancarray[top].size(); j++)
					{
						if (j == i)
							continue;
						int indh_ = ancarray[top][j];
						if (flagHs[i4H][v][j])
							continue;
						int h_ = L1[top][indh_].first;
						UIID res;
						if (T[h_].ran < T[h].ran)
							PCSPJoin(L1[v][indh_].second, L1[h_][indh].second, res);
						else
							PCSPJoin(L1[v][indh_].second, L2[h][indh_].second, res);
						if (res.z[DFAq0][q] != INF) {
							if (abs(res.z[DFAq0][q] - dis) < eps) {
								conditionflagq = true;
								break;
							}
						}
					}
					if (conditionflagq == false) {
						pruneflagh = false;
						break;
					}
				}
			}
			if (forpruneflag == false)
				pruneflagh = false;
			flagHs[i4H][v][i] = pruneflagh;
		}
	}
}

int freq[MAX_V], K;
vector<DI> sortH;

void preprocessPrunedSep(double alpha) {
	memset(map2sep, -1, sizeof(map2sep));
	int tothit = 0;
	default_random_engine gen(time(NULL));
	uniform_int_distribution<int> st(0, N - 1);
	for (int nq = 0; nq < 1000000; nq++) {
		int s = st(gen), t = st(gen);
		if (s == t)
			continue;
		vector<int> ancs, anct;
		int u1 = s, l = -1;
		while (u1 != MAX_V) {
			ancs.push_back(u1);
			u1 = T[u1].parent;
		}
		u1 = t;
		while (u1 != MAX_V) {
			anct.push_back(u1);
			u1 = T[u1].parent;
		}
		int i = ancs.size() - 1, j = anct.size() - 1, k = -1;
		while (i != -1 && j != -1) {
			if (ancs[i] == anct[j]) {
				i--, j--, k++;
			}
			else
				break;
		}
		if (i == -1)
			l = ancs[0];
		else if (j == -1)
			l = anct[0];
		else
			l = ancs[i + 1];
		int ind;
		if (l == s || l == t) {
			continue;
		}
		else {
			int cs = ancs[i], ct = anct[j];
			l = (ancarray[cs].size() < ancarray[ct].size()) ? cs : ct;
			if (ancarray[cs].size() == ancarray[ct].size())
				l = (cs < ct) ? cs : ct;
			freq[l] += 1;
			tothit++;
		}
	}
	for (int i = 0; i <= N; i++) {
		if (freq[i] != 0) {
			sortH.push_back(DI((double)freq[i] / (double)tothit, i));
		}
	}
	sort(sortH.begin(), sortH.end());
	double sum = 0;
	K = 0;
	for (int i = sortH.size() - 1; i >= 0; i--) {
		sum += sortH[i].first;
		K++;
		if (sum > alpha)
			break;
	}
	printf("Top%d sum%f\n", K, sum);
	K = min(K, 20);
	for (int i = 0; i < K; i++) {
		sepPrune(sortH[sortH.size() - 1 - i].second, i);
	}
}

void save(string filename) {
	filename += string("PCSPindex");
	ofstream of;
	of.open(filename.c_str(), ios::binary);
	of.write(reinterpret_cast<const char *>(&N), sizeof(int));
	bfssave.push(root);
	while (!bfssave.empty()) {
		int v = bfssave.front();
		bfssave.pop();
		int lenl1 = L1[v].size(), lenl2 = L2[v].size(), nx = T[v].X.size();
		indexsize += 5 + nx;
		of.write(reinterpret_cast<const char *>(&v), sizeof(int));
		of.write(reinterpret_cast<const char *>(&T[v].parent), sizeof(int));
		of.write(reinterpret_cast<const char *>(&nx), sizeof(int));
		of.write(reinterpret_cast<const char *>(&lenl1), sizeof(int));
		of.write(reinterpret_cast<const char *>(&lenl2), sizeof(int));
		for (int i = 0; i < nx; i++) {
			of.write(reinterpret_cast<const char *>(&T[v].X[i]), sizeof(int));
		}
		for (int i = 0; i < lenl1; i++) {
			int lend = MAX_es, tmp = (L1maxw[v][i] == INF) ? -1 : L1maxw[v][i];
			indexsize += 3 + lend;
			of.write(reinterpret_cast<const char *>(&tmp), sizeof(int));
			of.write(reinterpret_cast<const char *>(&lend), sizeof(int));
			int flag = 0;
			for (int q = 0; q < MAX_es; q++) {
				int tmpi = (L1[v][i].second.z[DFAq0][q] == INF) ? -1 : L1[v][i].second.z[DFAq0][q];
				flag = flag | (1 << q);
				of.write(reinterpret_cast<const char *>(&tmpi), sizeof(int));
			}
			of.write(reinterpret_cast<const char *>(&flag), sizeof(int));
		}
		for (int i = 0; i < lenl2; i++) {
			int lend = MAX_es, tmp = (L2maxw[v][i] == INF) ? -1 : L2maxw[v][i];
			indexsize += 3 + lend;
			of.write(reinterpret_cast<const char *>(&tmp), sizeof(int));
			of.write(reinterpret_cast<const char *>(&lend), sizeof(int));
			int flag = 0;
			for (int q = 0; q < MAX_es; q++) {
				int tmpi = (L2[v][i].second.z[DFAq0][q] == INF) ? -1 : L2[v][i].second.z[DFAq0][q];
				flag = flag | (1 << q);
				of.write(reinterpret_cast<const char *>(&tmpi), sizeof(int));
			}
			of.write(reinterpret_cast<const char *>(&flag), sizeof(int));
		}
		for (int i = 0; i < T[v].children.size(); i++) {
			bfssave.push(T[v].children[i]);
		}
	}
	for (int i4H = 0; i4H < K; i4H++) {
		for (int i = 0; i <= N; i++)
		{
			pindexsize += (long long)flagHs[i4H][i].size();
			for (int j = 0; j < flagHs[i4H][i].size(); j++) {
				int tmp = flagHs[i4H][i][j];
				of.write(reinterpret_cast<const char *>(&tmp), sizeof(int));
			}
		}
	}

	// 保存PS索引
	int psSize = L_out.size();
	of.write(reinterpret_cast<const char *>(&psSize), sizeof(int));
	for (const auto& pair : L_out) {
		int vertex = pair.first;
		int entryCount = pair.second.size();
		of.write(reinterpret_cast<const char *>(&vertex), sizeof(int));
		of.write(reinterpret_cast<const char *>(&entryCount), sizeof(int));

		for (const auto& entry : pair.second) {
			of.write(reinterpret_cast<const char *>(&entry.hub), sizeof(int));
			of.write(reinterpret_cast<const char *>(&entry.next_hop), sizeof(int));

			int pidSeqSize = entry.pid_seq.size();
			of.write(reinterpret_cast<const char *>(&pidSeqSize), sizeof(int));
			for (int pid : entry.pid_seq) {
				of.write(reinterpret_cast<const char *>(&pid), sizeof(int));
			}

			int labelSize = entry.path_labels.size();
			of.write(reinterpret_cast<const char *>(&labelSize), sizeof(int));
			for (int label : entry.path_labels) {
				of.write(reinterpret_cast<const char *>(&label), sizeof(int));
			}
		}
	}

	of.close();
}

long long pruneHoplinks, totlca, prunepc, totpc;

int PCSPQueryIPrune(int s, int t) {
	optw = INF;
	if (s == t)
		return 0;
	s--, t--;
	vector<int> ancs, anct;
	int u1 = s, l = -1;
	while (u1 != MAX_V) {
		ancs.push_back(u1);
		u1 = T[u1].parent;
	}
	u1 = t;
	while (u1 != MAX_V) {
		anct.push_back(u1);
		u1 = T[u1].parent;
	}
	int i = ancs.size() - 1, j = anct.size() - 1, k = -1;
	unordered_map<int, int> inds, indt;
	while (i != -1 && j != -1) {
		if (ancs[i] == anct[j]) {
			inds[ancs[i]] = i;
			indt[anct[j]] = j;
			i--, j--, k++;
		}
		else
			break;
	}
	if (i == -1)
		l = ancs[0];
	else if (j == -1)
		l = anct[0];
	else
		l = ancs[i + 1];
	int ind;
	if (l == s) {
		optw = L2maxw[t][ancs.size() - 1];
	}
	else if (l == t) {
		optw = L1maxw[s][anct.size() - 1];
	}
	else {
		int cs = ancs[i], ct = anct[j];
		l = (ancarray[cs].size() < ancarray[ct].size()) ? cs : ct;
		if (ancarray[cs].size() == ancarray[ct].size())
			l = (cs < ct) ? cs : ct;
		hopsize += ancarray[l].size() - 1;
#ifdef showstat
		totlca++;
#endif
		for (int i = 0; i + 1 < ancarray[l].size(); i++)
		{
			ind = ancarray[l][i];
			if (map2sep[l] != -1 && flagHs[map2sep[l]][s].size() != 0 && flagHs[map2sep[l]][s][i] == 1) {
#ifdef showstat
				pruneHoplinks++;
				prunepc += MAX_es;
#endif
				continue;
			}
			for (int q = 0; q < MAX_es; q++) {
				int d1 = L1[s][ind].second.z[DFAq0][q];
				if (d1 != INF) {
					for (int q_ = 0; q_ < MAX_es; q_++) {
						if (finalFlag[q_]) {
							int d2 = L2[t][ind].second.z[q][q_];
							if (d2 != INF) {
								optw = min(optw, d1 + d2);
								totpc++;
							}
						}
					}
				}
			}
		}
	}
	if (optw == INF)
		optw = -1;
	return optw;
}

struct edge {
	int from, to;
	int weight;
	char label;
	edge(int a, int b, int w, char l) {
		from = a, to = b, weight = w, label = l;
	}
};

vector<edge> alledges;

int main(int argc, char * argv[]) {
	string sfile, sq, regL, srandom;
	FILE *fp_query, *fp_network;
	if (argc > 1)
		sfile = string(argv[1]);
	else
		sfile = string("NYC");
	if (argc > 2)
		sq = string(argv[2]);
	else
		sq = string("q1");
	if (argc > 3)
		regL = string(argv[3]);
	else
		regL = string("A2*D1*A2*");
	if (argc > 4)
		srandom = string(argv[4]);
	else
		srandom = string("0.94");
	string prefix = string("../data/") + sfile + string("/");
	string graphfile = prefix + string("USA-road-l.") + sfile + (".gr");
	fp_network = fopen(graphfile.c_str(), "r");
	char ch, buffer[100];
	int u, v, cat2;
	double w;
	char cat1;

	for (int i = 0; i < 4; i++)
		fgets(buffer, 90, fp_network);
	for (int i = 0; i < 4; i++)
		fgetc(fp_network);
	fscanf(fp_network, "%d%d", &N, &M);
	for (int i = 0; i < 3; i++)
		fgets(buffer, 90, fp_network);
	for (int i = 0; i < M; i++) {
		fscanf(fp_network, "%c%d%d%lf%c%c%d", &ch, &u, &v, &w, &cat1, &cat1, &cat2);
		fgets(buffer, 90, fp_network);
		u--;
		v--;
		cat2 = (cat2 > 5) ? 5 : cat2;
		char l = (cat1 - 'A') * 5 + cat2 - 1 + 'a';
		if (i % 2 == 0) {
			adjo[u][v] = 1;
			adjo[v][u] = 1;
			alledges.push_back(edge(u, v, (int)(w * 100), l));
		}
	}

	Reg2minDFA(regL);
	cout << endl;
	DFAq0 = minDfa.startState;
	std::chrono::high_resolution_clock::time_point t1, t2;
	std::chrono::duration<double> time_span;
	double runT;

	t1 = std::chrono::high_resolution_clock::now();
	string ordername = string("../data/") + sfile + string("/") + string("order.txt");
	if (0) {
		genorder(ordername, 1);
	}
	else {
		ordergen.assign(N, -1);
		FILE *fpord = fopen(ordername.c_str(), "r");
		for (int i = 0; i < N; i++) {
			fscanf(fpord, "%d", &T[i].ran);
			ordergen[T[i].ran] = i;
		}
	}
	t2 = std::chrono::high_resolution_clock::now();
	time_span = std::chrono::duration_cast<std::chrono::duration<double>>(t2 - t1);
	runT = time_span.count();
	cout << "Order Generation Time " << runT << endl;

	for (int i = 0; i < 26; i++) {
		if (minDfa.terminator.count(i + 'a')) {
			for (int j = 0; j < minDfaStateNum; j++) {
				int toS = minDfa.trans[j][i];
				if (toS != -1) {
					char2mat[i][j][toS] = -1;
				}
			}
		}
	}

	// 修改边分配部分，添加PLF和标签信息
	for (int i = 0; i < alledges.size(); i++)
	{
		int f = alledges[i].from, t = alledges[i].to;
		int w = alledges[i].weight;
		if (T[f].ran > T[t].ran)
			swap(f, t);
		adjT[f][t] = 1;
		HIID tmp = char2mat[alledges[i].label - 'a'];
		HIID::iterator it;
		for (it = tmp.begin(); it != tmp.end(); it++) {
			HID::iterator iit;
			for (iit = it->second.begin(); iit != it->second.end(); iit++) {
				adj[f][t].z[it->first][iit->first] = w;

				// 添加PLF信息
				PLF edgePlf;
				edgePlf.f->push_back(Segment(0.0, w));
				adj[f][t].plf[it->first][iit->first] = edgePlf;

				// 添加标签信息
				adj[f][t].labels[it->first][iit->first] = { alledges[i].label - 'a' };
			}
		}
		adj[t][f] = adj[f][t];
	}

	string setres;

	t1 = std::chrono::high_resolution_clock::now();
	treedec();
	t2 = std::chrono::high_resolution_clock::now();
	time_span = std::chrono::duration_cast<std::chrono::duration<double>>(t2 - t1);
	runT = time_span.count();
	cout << "Tree Decomposition Time " << runT << endl;
	cout << "Tree Width " << treewidth << endl;
	setres += string("Tree Decomposition Time ") + to_string(runT) + string("\n");

	t1 = std::chrono::high_resolution_clock::now();
	labeling();  // 这里会自动构建PS索引
	t2 = std::chrono::high_resolution_clock::now();
	time_span = std::chrono::duration_cast<std::chrono::duration<double>>(t2 - t1);
	runT = time_span.count();
	cout << "Labeling Time " << runT << endl;
	cout << "Tree Height " << treeheight << endl;
	cout << "Tree Avg. Height " << treeavgheight / N << endl;
	cout << "Max. Label Size " << maxlabelsize << endl;
	cout << "Avg. Label Size " << avglabelsize / treeavgheight << endl;
	setres += string("Labeling Time ") + to_string(runT) + string("\n");
	setres += string("Tree Width ") + to_string(treewidth) + string("\n");
	setres += string("Tree Height ") + to_string(treeheight) + string("\n");
	setres += string("Tree Avg. Height ") + to_string(treeavgheight / N) + string("\n");
	setres += string("Max. Label Size ") + to_string(maxlabelsize) + string("\n");
	setres += string("Avg. Label Size ") + to_string(avglabelsize / treeavgheight) + string("\n");

	cout << endl;
	double alpha = stof(srandom.c_str());
	if (argc > 4 && alpha > 0) {
		cout << "Pruning... " << endl;
		t1 = std::chrono::high_resolution_clock::now();
		preprocessPrunedSep(alpha);
		t2 = std::chrono::high_resolution_clock::now();
		time_span = std::chrono::duration_cast<std::chrono::duration<double>>(t2 - t1);
		runT = time_span.count();
		cout << "Pruning Index Time " << runT << endl;
		setres += string("Pruning Index Time ") + to_string(runT) + string("\n");
	}

	t1 = std::chrono::high_resolution_clock::now();
	save(string("../data/") + sfile + string("/"));
	t2 = std::chrono::high_resolution_clock::now();
	time_span = std::chrono::duration_cast<std::chrono::duration<double>>(t2 - t1);
	runT = time_span.count();
	cout << "Saving Time " << runT << endl;
	cout << "Index Size " << (double)indexsize * 4 / 1000000 << "MB" << endl;
	cout << "Pruning Index Size " << (double)pindexsize * 4 / 1000000 << "MB" << endl;
	cout << "PS Index Size " << (double)globalPool.size() * sizeof(GlobalParam) / 1000000 << "MB" << endl;
	setres += string("Saving Time ") + to_string(runT) + string("\n");
	setres += string("Index Size ") + to_string((double)indexsize * 4 / 1000000) + string("MB\n");
	setres += string("Pruning Index Size ") + to_string((double)pindexsize * 4 / 1000000) + string("MB\n");

	cout << endl << "Querying... " << endl;

	for (int qi = 0; qi < 1; qi++) {
		vector<II> queryset;
		vector<double> ans;  // 改为double
		string s3 = string("../data/") + sfile + string("/") + string("q") + to_string(qi + 1);
		fp_query = fopen(s3.c_str(), "r");
		int qs, qt;
		while (~fscanf(fp_query, "%d%d", &qs, &qt)) {
			queryset.push_back(II(qs, qt));
		}
		fclose(fp_query);
		int qn = queryset.size();
		t1 = std::chrono::high_resolution_clock::now();
		for (int i = 0; i < queryset.size(); i++) {
			// 可以选择使用原始查询或PS索引查询
			ans.push_back(PCSPQueryIPrune(queryset[i].first, queryset[i].second));
			// 或者使用PS索引查询：
			// ans.push_back(queryPS(queryset[i].first - 1, queryset[i].second - 1, 0.0));
		}
		t2 = std::chrono::high_resolution_clock::now();
		time_span = std::chrono::duration_cast<std::chrono::duration<double>>(t2 - t1);
		runT = time_span.count();
	}

	for (int qi = 0; qi < 10; qi++) {
		vector<II> queryset;
		vector<double> ans;
		pruneHoplinks = hopsize = prunepc = totlca = totpc = 0;
		string s3 = string("../data/") + sfile + string("/") + string("q") + to_string(qi + 1);
		fp_query = fopen(s3.c_str(), "r");
		int qs, qt;
		while (~fscanf(fp_query, "%d%d", &qs, &qt)) {
			queryset.push_back(II(qs, qt));
		}
		fclose(fp_query);
		int qn = queryset.size();
		t1 = std::chrono::high_resolution_clock::now();
		for (int i = 0; i < qn; i++) {
			ans.push_back(PCSPQueryIPrune(queryset[i].first, queryset[i].second));
		}
		t2 = std::chrono::high_resolution_clock::now();
		time_span = std::chrono::duration_cast<std::chrono::duration<double>>(t2 - t1);
		runT = time_span.count();
		cout << (string("q") + to_string(qi + 1)).c_str() << "Query Time\n" << runT * 1000 << endl;
		setres += string("q") + to_string(qi + 1);
		setres += string(" Query Time \n") + to_string(runT * 1000) + string("\n");
#ifdef showstat
		cout << "Prune #Hoplinks " << pruneHoplinks << endl;
		cout << "Prune #PC " << prunepc << " over " << totpc << endl;
		setres += string("Prune #Hoplinks ") + to_string(pruneHoplinks) + ("\n");
		setres += string("Prune #PC ") + to_string(prunepc) + string(" over") + to_string(totpc) + string("\n");
		cout << "# of Hoplinks " << hopsize << endl;
#endif
		setres += string("# of Hoplinks ") + to_string(hopsize) + string("\n");

		FILE *fp_out = fopen((prefix + sfile + string("q") + to_string(qi + 1) + string("PCSPResults")).c_str(), "w");
		for (int i = 0; i < ans.size(); i++)
			fprintf(fp_out, "%f\n", ans[i]);
		fclose(fp_out);
		setres += string("\n");
	}

	FILE *fp_record = fopen("PCSPRecord.txt", "a");
	fprintf(fp_record, "%s %s %s\n", sfile.c_str(), regL.c_str(), srandom.c_str());
	fprintf(fp_record, "%s\n", setres.c_str());
	fclose(fp_record);
	return 0;
}