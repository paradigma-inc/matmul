"""Checkpoint patch for FlipGraphGPU (https://github.com/dronperminov/FlipGraphGPU) at commit ca8ac1c0 (GF(2) build only).

Adds a periodic dump of the lowest-rank schemes, restart offsets and a clean stop on SIGTERM/SIGUSR1.
It does not change the search itself.

FlipGraphGPU is by A. Perminov and is not included here. This file does not reproduce its source: each edit is given
by line number in the pinned file, as (file, first line, number of lines removed, lines inserted), and only the inserted
or modified lines are written out. The pinned files are checked by SHA-256 before patching, and the patched files after.

Usage: python3 patch_ckpt.py <FlipGraphGPU checkout at ca8ac1c0>
"""
import hashlib, os, sys

PIN_SHA = {
    "src/main_flip_graph.cu": "5fc01da60a15306e870419132efaefa7fc6bdc76a57482e355262f9da43b06fd",
    "src/entities/flip_graph.cu": "6ed4671993c139bf2f42032c1b1d95c8c28c995d4fc4ccc212dfaaacd5078e52",
    "src/entities/flip_graph.cuh": "b7adb90f910c6d8b7eeca0807ccb311d9b711830325db24a3ef817e66a9fb230"
}

PATCHED_SHA = {
    "src/main_flip_graph.cu": "eddf310e57cf76f1614415d4db5219a78b7358c1e94ad373dc56c1bada5c35dd",
    "src/entities/flip_graph.cu": "1355b092d33e662c39ef546df1dcb3f02b36f3fe3732f2ce45fe171de4a0a5c2",
    "src/entities/flip_graph.cuh": "0346c834ca73a046791486a0e74380054b08c7ea0b5bc3961a0514b894a26b21"
}

# (file, 0-based index of the first original line affected, number of original lines removed, text inserted)
EDITS = [
    ('src/main_flip_graph.cu', 2, 0,
     '#include <csignal>\n'
    ),
    ('src/main_flip_graph.cu', 5, 0,
     '\n'
     'static void onStopSignal(int) {  // ckpt patch\n'
     '    flipGraphStop = 1;\n'
     '}\n'
    ),
    ('src/main_flip_graph.cu', 25, 0,
     '    parser.add("--dump-path", ArgType::String, "PATH", "ckpt: population dump file", "null");\n'
     '    parser.add("--dump-period", ArgType::Natural, "INT", "ckpt: dump every N iterations (0 = never)", "0");\n'
     '    parser.add("--dump-count", ArgType::Natural, "INT", "ckpt: walkers per dump (0 = all)", "0");\n'
     '    parser.add("--start-iteration", ArgType::Natural, "INT", "ckpt: iteration offset", "0");\n'
     '    parser.add("--start-elapsed", ArgType::Real, "REAL", "ckpt: seconds offset", "0");\n'
    ),
    ('src/main_flip_graph.cu', 87, 0,
     '    flipGraph.setCheckpoint(parser.get("--dump-path"), std::stoi(parser.get("--dump-period")), std::stoi(parser.get("--dump-count")),\n'
     '                            std::stoi(parser.get("--start-iteration")), std::stod(parser.get("--start-elapsed")));\n'
     '    std::cout << "- ckpt: dump path " << parser.get("--dump-path") << ", period " << parser.get("--dump-period") << ", count " << parser.get("--dump-count")\n'
     '              << ", start iteration " << parser.get("--start-iteration") << ", start elapsed " << parser.get("--start-elapsed") << std::endl;\n'
     '    std::signal(SIGTERM, onStopSignal);\n'
     '    std::signal(SIGUSR1, onStopSignal);\n'
    ),
    ('src/entities/flip_graph.cu', 1, 0,
     '\n'
     'volatile sig_atomic_t flipGraphStop = 0;  // ckpt patch\n'
    ),
    ('src/entities/flip_graph.cu', 291, 1,
     '        report(startTime, startIteration + iteration + 1, elapsedTimes, logPeriod);\n'
    ),
    ('src/entities/flip_graph.cu', 299, 0,
     '\n'
     '        // ckpt patch: periodic dump, and a final dump then a clean stop on SIGTERM/SIGUSR1\n'
     '        bool stop = flipGraphStop != 0;\n'
     '        if (dumpPeriod > 0 && (stop || (iteration + 1) % dumpPeriod == 0)) {\n'
     '            double own = std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::high_resolution_clock::now() - startTime).count() / 1000.0;\n'
     '            dump(startIteration + iteration + 1, startElapsed + own);\n'
     '        }\n'
     '        if (stop) {\n'
     '            std::cout << "ckpt: stopped by signal after iteration " << (startIteration + iteration + 1) << std::endl;\n'
     '            return;\n'
     '        }\n'
    ),
    ('src/entities/flip_graph.cu', 300, 0,
     '}\n'
     '\n'
     'void FlipGraph::setCheckpoint(const std::string &dumpPath, int dumpPeriod, int dumpCount, int startIteration, double startElapsed) {\n'
     '    this->dumpPath = dumpPath;\n'
     '    this->dumpPeriod = dumpPath == "null" ? 0 : dumpPeriod;\n'
     '    this->dumpCount = dumpCount;\n'
     '    this->startIteration = startIteration;\n'
     '    this->startElapsed = startElapsed;\n'
     '}\n'
     '\n'
     'void FlipGraph::dump(int iteration, double elapsed) {\n'
     '#ifdef SCHEME_INTEGER\n'
     '    std::cout << "dump: not supported for ZT" << std::endl;\n'
     '#else\n'
     '    int count = dumpCount > 0 && dumpCount < schemesCount ? dumpCount : schemesCount;\n'
     '    std::vector<int> indices(schemesCount);\n'
     '    for (int i = 0; i < schemesCount; i++)\n'
     '        indices[i] = i;\n'
     '    std::partial_sort(indices.begin(), indices.begin() + count, indices.end(), [this](int a, int b) { return schemes[a].m < schemes[b].m; });\n'
     '\n'
     '    std::string tmp = dumpPath + ".tmp";\n'
     '    std::ofstream f(tmp);\n'
     '    f << count << "\\n";\n'
     '    for (int k = 0; k < count; k++) {\n'
     '        const Scheme &s = schemes[indices[k]];\n'
     '        f << s.n[0] << " " << s.n[1] << " " << s.n[2] << " " << s.m << "\\n";\n'
     '        for (int i = 0; i < 3; i++)\n'
     '            for (int index = 0; index < s.m; index++)\n'
     '                for (int j = 0; j < s.nn[i]; j++)\n'
     "                    f << int((s.uvw[i][index] >> j) & 1) << (j + 1 < s.nn[i] ? ' ' : '\\n');\n"
     '    }\n'
     '    f.close();\n'
     '    if (!f) {\n'
     '        std::cout << "dump: write failed: " << tmp << std::endl;\n'
     '        return;\n'
     '    }\n'
     '    if (std::rename(tmp.c_str(), dumpPath.c_str()) != 0) {\n'
     '        std::cout << "dump: rename failed: " << dumpPath << std::endl;\n'
     '        return;\n'
     '    }\n'
     '\n'
     '    std::string metaTmp = dumpPath + ".meta.tmp";\n'
     '    std::ofstream mf(metaTmp);\n'
     '    mf << "iterations " << iteration << "\\nseconds " << elapsed << "\\ncount " << count << "\\nmin_rank " << schemes[indices[0]].m << "\\n";\n'
     '    mf.close();\n'
     '    if (!mf || std::rename(metaTmp.c_str(), (dumpPath + ".meta").c_str()) != 0) {\n'
     '        std::cout << "dump: meta write failed" << std::endl;\n'
     '        return;\n'
     '    }\n'
     '    std::cout << "dump: " << count << " schemes, iteration " << iteration << ", seconds " << elapsed << ", min rank " << schemes[indices[0]].m << " -> " << dumpPath << std::endl;\n'
     '#endif\n'
    ),
    ('src/entities/flip_graph.cuh', 4, 0,
     '#include <csignal>\n'
     '#include <cstdio>\n'
     '#include <fstream>\n'
    ),
    ('src/entities/flip_graph.cuh', 19, 0,
     '\n'
     'extern volatile sig_atomic_t flipGraphStop;  // ckpt patch: set by SIGTERM/SIGUSR1 in main\n'
    ),
    ('src/entities/flip_graph.cuh', 52, 0,
     '\n'
     '    // ckpt patch\n'
     '    std::string dumpPath = "null";\n'
     '    int dumpPeriod = 0;\n'
     '    int dumpCount = 0;\n'
     '    int startIteration = 0;\n'
     '    double startElapsed = 0;\n'
    ),
    ('src/entities/flip_graph.cuh', 58, 0,
     '    void setCheckpoint(const std::string &dumpPath, int dumpPeriod, int dumpCount, int startIteration, double startElapsed);\n'
    ),
    ('src/entities/flip_graph.cuh', 65, 0,
     '    void dump(int iteration, double elapsed);\n'
    ),
]


def main(tree):
    for rel, want in PIN_SHA.items():
        got = hashlib.sha256(open(os.path.join(tree, rel), "rb").read()).hexdigest()
        if got != want:
            print("PIN MISMATCH", rel, got)
            sys.exit(2)
    lines = {rel: open(os.path.join(tree, rel)).read().splitlines(keepends=True) for rel in PIN_SHA}
    # apply from the bottom of each file up, so earlier line numbers stay valid
    for rel, i, n, *txt in sorted(EDITS, key=lambda e: (e[0], -e[1])):
        lines[rel][i:i + n] = "".join(txt).splitlines(keepends=True)
    patched = {rel: "".join(ls) for rel, ls in lines.items()}
    for rel, t in patched.items():  # check every file before writing any of them
        got = hashlib.sha256(t.encode()).hexdigest()
        if got != PATCHED_SHA[rel]:
            print("RESULT MISMATCH", rel, got)
            sys.exit(3)
    for rel, t in patched.items():
        open(os.path.join(tree, rel), "w").write(t)
        print("patched", rel, PATCHED_SHA[rel])
    print("PATCH OK", len(EDITS), "edits")


if __name__ == "__main__":
    main(sys.argv[1])
