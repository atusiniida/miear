// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include <map>
#include <string>
#include <vector>
#include <cmath>
#include <chrono>
#include <iomanip>
#include <sstream>

using namespace Rcpp;
using namespace arma;
using namespace std;

static double elapsedSec(const chrono::steady_clock::time_point &t0)
{
	return chrono::duration<double>(chrono::steady_clock::now() - t0).count();
}

static void logLine(const string &msg, const chrono::steady_clock::time_point &t0)
{
	Rcpp::Rcout << "[" << std::fixed << std::setprecision(1) << elapsedSec(t0)
	            << "s] " << msg << std::endl;
	R_FlushConsole();
}

// Entropy of the normalized singular value spectrum of X (Algorithm 1, Step 1).
// p_i = s_i / sum(s); D = -sum(p_i log p_i), with p_i == 0 contributing 0.
static double entropyFromSingularValues(const vec &s)
{
	double total = arma::sum(s);
	if (total <= 0.0) return 0.0;
	double d = 0.0;
	for (arma::uword i = 0; i < s.n_elem; i++) {
		double p = s(i) / total;
		if (p > 1e-15) {
			d -= p * std::log(p);
		}
	}
	return d;
}

// Singular values only (fast path used for null/permutation sampling).
static double entropyOfSubmatrix(const mat &X)
{
	vec s;
	arma::svd(s, X);
	return entropyFromSingularValues(s);
}

// Draws a random subset of `size` row indices out of `ng` genes (0-based),
// using R's RNG (via Rcpp::sample) so results are reproducible with set.seed().
static uvec randomGeneIndices(int ng, int size)
{
	IntegerVector idx = Rcpp::sample(ng, size, false); // 1-based, without replacement
	uvec out(size);
	for (int i = 0; i < size; i++) out(i) = (arma::uword)(idx[i] - 1);
	return out;
}

// Per-size cache of null entropy values, grown on demand and reused across
// gene sets of the same size within a single miea_cpp() call.
class NullPoolCache {
public:
	NullPoolCache(const mat &E) : E(E) {}

	// Ensure at least `minCount` null entropy values are available for `size`,
	// sampling additional random gene sets as needed. Returns the pool.
	// If verbose and a non-trivial number of new draws are needed, logs
	// progress (this is where most of the runtime for significant gene
	// sets goes, so it's the most useful place to show it's still working).
	const vector<double>& ensure(int size, int minCount, bool verbose,
	                              const chrono::steady_clock::time_point &t0)
	{
		vector<double> &pool = pools[size];
		int needed = minCount - (int)pool.size();
		if (verbose && needed >= 500) {
			logLine("  growing null pool for gene set size " + std::to_string(size) +
			        ": " + std::to_string(pool.size()) + " -> " + std::to_string(minCount) +
			        " permutations...", t0);
		}
		int reportEvery = 5000;
		int nextReport = (int)pool.size() + reportEvery;
		while ((int)pool.size() < minCount) {
			uvec idx = randomGeneIndices((int)E.n_rows, size);
			mat X = E.rows(idx);
			pool.push_back(entropyOfSubmatrix(X));
			if (verbose && needed >= 500 && (int)pool.size() >= nextReport) {
				logLine("    ... " + std::to_string(pool.size()) + " / " +
				        std::to_string(minCount), t0);
				nextReport += reportEvery;
			}
		}
		return pool;
	}

private:
	const mat &E;
	map<int, vector<double> > pools;
};

static void meanSd(const vector<double> &v, int n, double &mean, double &sd)
{
	double sum = 0.0;
	for (int i = 0; i < n; i++) sum += v[i];
	mean = sum / n;
	double ss = 0.0;
	for (int i = 0; i < n; i++) {
		double d = v[i] - mean;
		ss += d * d;
	}
	sd = (n > 1) ? std::sqrt(ss / (n - 1)) : 0.0;
}

static double empiricalPvalue(const vector<double> &pool, int n, double dobs)
{
	int count = 0;
	for (int i = 0; i < n; i++) {
		if (pool[i] <= dobs) count++;
	}
	return (1.0 + count) / (double)(n + 1);
}

// [[Rcpp::export]]
List miea_cpp(NumericMatrix expr,
              List geneSets,
              int minGeneSetSize,
              int maxGeneSetSize,
              int screeningB,
              double screeningZ,
              bool adaptive,
              int permB0, int permB1, int permB2,
              double pStop0, double pStop1,
              bool verbose)
{
	Rcpp::RNGScope rngScope;
	chrono::steady_clock::time_point t0 = chrono::steady_clock::now();

	RObject dimnamesAttr = expr.attr("dimnames");
	if (dimnamesAttr.isNULL()) stop("expr must have rownames (gene ids)");
	List dimnames(dimnamesAttr);
	RObject rnAttr = dimnames[0];
	if (rnAttr.isNULL()) stop("expr must have rownames (gene ids)");
	CharacterVector geneNamesR(rnAttr);
	int ng = expr.nrow();
	int ns = expr.ncol();

	CharacterVector sampleNamesR;
	RObject cnAttr = dimnames[1];
	if (!cnAttr.isNULL()) {
		sampleNamesR = CharacterVector(cnAttr);
	} else {
		sampleNamesR = CharacterVector(ns);
		for (int j = 0; j < ns; j++) sampleNamesR[j] = "V" + std::to_string(j + 1);
	}

	vector<string> geneNames(ng);
	map<string, int> gene2idx;
	for (int i = 0; i < ng; i++) {
		geneNames[i] = as<string>(geneNamesR[i]);
		gene2idx[geneNames[i]] = i;
	}

	// E: ng x ns matrix, each row standardized to mean 0, sd 1 (sample sd).
	mat E(expr.begin(), ng, ns, false, true);
	for (int i = 0; i < ng; i++) {
		rowvec row = E.row(i);
		double m = arma::mean(row);
		double sdv = arma::stddev(row); // N-1 denominator, matches R's scale()/sd()
		if (sdv < 1e-12) {
			E.row(i).zeros();
		} else {
			E.row(i) = (row - m) / sdv;
		}
	}

	NullPoolCache nullPool(E);

	CharacterVector gsNames = geneSets.names();
	if (gsNames.isNULL()) stop("geneSets must be a named list of character vectors");

	if (verbose) {
		logLine("miea: analyzing " + std::to_string(geneSets.size()) + " gene sets (" +
		        std::to_string(ng) + " genes x " + std::to_string(ns) + " samples)", t0);
	}

	vector<string> out_id;
	vector<double> out_score, out_zscore, out_pvalue;
	vector<string> out_method;
	vector<int> out_nGenes, out_nPerm;
	vector<vector<double> > out_activity;
	List out_loading;
	CharacterVector loadingNames;

	int n = geneSets.size();
	for (int gi = 0; gi < n; gi++) {
		string id = as<string>(gsNames[gi]);
		CharacterVector members = geneSets[gi];

		vector<int> idxVec;
		vector<string> usedGenes;
		for (int k = 0; k < members.size(); k++) {
			string g = as<string>(members[k]);
			map<string, int>::iterator it = gene2idx.find(g);
			if (it != gene2idx.end()) {
				idxVec.push_back(it->second);
				usedGenes.push_back(g);
			}
		}
		int size = (int)idxVec.size();
		if (size < minGeneSetSize || size > maxGeneSetSize) {
			if (verbose) {
				logLine("[" + std::to_string(gi + 1) + "/" + std::to_string(n) + "] " +
				        id + ": skipped (size " + std::to_string(size) + " out of range)", t0);
			}
			continue;
		}

		if (verbose) {
			logLine("[" + std::to_string(gi + 1) + "/" + std::to_string(n) + "] " +
			        id + " (n=" + std::to_string(size) + ")...", t0);
		}

		uvec idx(size);
		for (int k = 0; k < size; k++) idx(k) = (arma::uword)idxVec[k];
		mat X = E.rows(idx);

		mat U, V;
		vec S;
		arma::svd_econ(U, S, V, X, "both");
		double dobs = entropyFromSingularValues(S);

		// Step 2: fast screening against a per-size null distribution.
		const vector<double> &pool0 = nullPool.ensure(size, screeningB, verbose, t0);
		double mu, sigma;
		meanSd(pool0, screeningB, mu, sigma);
		double z = (sigma > 1e-12) ? (dobs - mu) / sigma : 0.0;

		double pvalue;
		string method;
		int nPerm;

		if (adaptive && z < screeningZ) {
			// Step 3: adaptive permutation.
			const vector<double> &poolA = nullPool.ensure(size, permB0, verbose, t0);
			pvalue = empiricalPvalue(poolA, permB0, dobs);
			nPerm = permB0;
			if (pvalue < pStop0) {
				const vector<double> &poolB = nullPool.ensure(size, permB1, verbose, t0);
				pvalue = empiricalPvalue(poolB, permB1, dobs);
				nPerm = permB1;
				if (pvalue < pStop1) {
					const vector<double> &poolC = nullPool.ensure(size, permB2, verbose, t0);
					pvalue = empiricalPvalue(poolC, permB2, dobs);
					nPerm = permB2;
				}
			}
			method = "permutation";
		} else {
			pvalue = R::pnorm(z, 0.0, 1.0, 1, 0);
			method = "normal_approx";
			nPerm = 0;
		}

		if (verbose) {
			ostringstream oss;
			oss << "  -> score=" << std::setprecision(4) << dobs
			    << " z=" << std::setprecision(3) << z
			    << " method=" << method
			    << " pvalue=" << std::setprecision(4) << pvalue
			    << " nPerm=" << nPerm;
			logLine(oss.str(), t0);
		}

		// Algorithm 2 & 3: activity profile and gene loading from the leading
		// singular vectors, with sign fixed against the module's mean profile.
		vec activity = S(0) * V.col(0);
		vec loading = U.col(0);

		rowvec meanExpr = arma::mean(X, 0);
		double num = 0.0, sa = 0.0, sm = 0.0;
		double aMean = arma::mean(activity);
		double mMean = arma::mean(meanExpr);
		for (int j = 0; j < ns; j++) {
			double da = activity(j) - aMean;
			double dm = meanExpr(j) - mMean;
			num += da * dm;
			sa += da * da;
			sm += dm * dm;
		}
		double corr = (sa > 0 && sm > 0) ? num / std::sqrt(sa * sm) : 0.0;
		if (corr < 0) {
			activity = -activity;
			loading = -loading;
		}

		out_id.push_back(id);
		out_score.push_back(dobs);
		out_zscore.push_back(z);
		out_pvalue.push_back(pvalue);
		out_method.push_back(method);
		out_nGenes.push_back(size);
		out_nPerm.push_back(nPerm);
		out_activity.push_back(vector<double>(activity.begin(), activity.end()));

		NumericVector loadingVec(loading.begin(), loading.end());
		loadingVec.names() = wrap(usedGenes);
		out_loading.push_back(loadingVec);
		loadingNames.push_back(id);
	}

	int nOut = (int)out_id.size();
	NumericMatrix activityMat(nOut, ns);
	for (int i = 0; i < nOut; i++) {
		for (int j = 0; j < ns; j++) activityMat(i, j) = out_activity[i][j];
	}
	rownames(activityMat) = wrap(out_id);
	colnames(activityMat) = sampleNamesR;

	out_loading.names() = loadingNames;

	if (verbose) {
		logLine("miea: done, " + std::to_string(nOut) + " / " + std::to_string(n) +
		        " gene sets analyzed", t0);
	}

	DataFrame result = DataFrame::create(
		Named("id") = wrap(out_id),
		Named("score") = wrap(out_score),
		Named("zscore") = wrap(out_zscore),
		Named("pvalue") = wrap(out_pvalue),
		Named("method") = wrap(out_method),
		Named("nGenes") = wrap(out_nGenes),
		Named("nPerm") = wrap(out_nPerm),
		Named("stringsAsFactors") = false
	);

	return List::create(
		Named("result") = result,
		Named("activity") = activityMat,
		Named("loading") = out_loading
	);
}
