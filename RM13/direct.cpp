// Independent direct checks for the four RM(1,13) witnesses.
// Freeman Slaughter, University of South Florida, fslaughter@usf.edu
// In the directory with the four hex files, run
// c++ -O2 -std=c++17 direct.cpp -o direct && ./direct

#include <fstream>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

using Bits = std::vector<int>;
using Histogram = std::map<int, int>;
using Forms = std::vector<std::tuple<int, int, int>>; // direction, slope, constant

// RM11-1000/word1000.hex and RM11-1000/word1000-alt.hex, respectively.
const std::string seeds[] = {
    "4cdd540eedcf68330e1a98db5f327ba5f9f3d0f554c2980fd70ec286a4b79f69"
    "5432bd3f347da4c3686f77c23262e799af98eba4bb68a85532a40e68c2985401"
    "32bb7016b7f32a4d8ca4b0e7f526ed1b6f3f0eaf1c468ad17d4ae0682c7bf987"
    "c452dbcfc2eba235c89fdd923898bd635f58d794776454a932a40e68c2985401"
    "3258ddcf2c46ed4d5fa4db921c7b2a1bc8520e94f5f3f9d1c49fd768b7268a87"
    "7d3fb016c264bd356f4a70e77798a2638cbbe0af38eb54a932a40e68c2985401"
    "cd6788c05b3d84cc505b423dab48975a97cdf15ba03060f0ab90149712cd6796"
    "280c67f13d97183c06f1ab2444675b66f1223d0acd82abaab3e52f79cb9d57fe",
    "b311f49e2103eab3cee5f881057621e509032f057ce6ba2f415ef279bc210979"
    "dc7a8103cb41aecbec0911d63e9d819d05da41b6116e5757b3e52f79cb9d57ff"
    "cd88751f84c06bcd8f5bb9425037485b6030f1a05dc79bf1144fe397ad129097"
    "d573180c3d28a73de90644d33b6724670ad982b5226dababb3e52f79cb9d57ff"
    "b3da1103bce621b305e581d67c21eae5ec7a2fb60503092fdc0941792176ba79"
    "4103f89ecb6e81cb095ef481119dae9dce11f2053e415757b3e52f79cb9d57ff"
    "4c26bbf35238b732f51ae72ca2ed94a4168cd04aaf3f6f0e2af97d867bc86468"
    "ebcf46e03492dbc29fb08abddd62589870771c5fc4d7a85432a40e68c2985400"
};

Bits decode(const std::string &s, int size) {
    if (s.size() * 4 != static_cast<std::size_t>(size))
        throw std::runtime_error("wrong hex length");
    const std::string digits = "0123456789abcdef";
    Bits bits;
    for (auto it = s.rbegin(); it != s.rend(); ++it) {
        auto digit = digits.find(*it);
        if (digit == std::string::npos) throw std::runtime_error("invalid hex digit");
        for (int j = 0; j < 4; ++j) bits.push_back((digit >> j) & 1);
    }
    return bits;
}

Bits parity_table() {
    Bits p(8192);
    for (int i = 1; i < 8192; ++i) p[i] = p[i / 2] ^ (i % 2);
    return p;
}
const Bits parity = parity_table();

void check(const std::string &label, const Bits &f, int expected_balanced,
           const Forms &expected_forms) {
    int n = static_cast<int>(f.size());
    Histogram distances;
    for (int a = 0; a < n; ++a) {
        for (int b = 0; b <= 1; ++b) {
            int d = 0;
            for (int x = 0; x < n; ++x) d += f[x] ^ parity[a & x] ^ b;
            ++distances[d];
        }
    }
    const Histogram expected = n == 2048
        ? Histogram{{1000,1792}, {1016,256}, {1032,256}, {1048,1792}}
        : Histogram{{4048,7168}, {4080,1024}, {4112,1024}, {4144,7168}};
    if (distances != expected) throw std::runtime_error(label + " distance mismatch");

    Forms forms;
    int balanced = 0;
    for (int h = 1; h < n; ++h) {
        auto derivative = [&](int x) { return f[x] ^ f[x ^ h]; };
        // Only one affine function can agree at zero and all basis vectors.
        int b = derivative(0), a = 0;
        for (int e = 1; e < n; e *= 2)
            if (derivative(e) != b) a |= e;
        bool affine = true;
        int weight = 0;
        for (int x = 0; x < n; ++x) {
            int value = derivative(x);
            weight += value;
            if (value != (parity[a & x] ^ b)) affine = false;
        }
        if (affine) forms.emplace_back(h, a, b);
        if (2 * weight == n) ++balanced;
    }
    if (balanced != expected_balanced || forms != expected_forms)
        throw std::runtime_error(label + " derivative mismatch");
    std::cout << label << "  (distance, count)";
    for (auto [d, count] : distances) std::cout << " (" << d << ", " << count << ")";
    std::cout << "  balanced " << balanced << "  affine directions";
    if (forms.empty()) std::cout << " none";
    for (auto [h, a, b] : forms) std::cout << " " << h;
    std::cout << '\n';
}

int main(int argc, char **argv) try {
    if (argc > 2) throw std::runtime_error("usage: direct [directory]");
    const std::string dir = argc == 2 ? argv[1] : ".";
    const Forms direct_forms{{2048,4096,0}, {4096,2048,0}, {6144,6144,1}};
    for (int k = 0; k < 2; ++k) {
        Bits seed = decode(seeds[k], 2048);
        check(k ? "seed B" : "seed A", seed, k ? 738 : 696, {});
        Bits word;
        for (int t = 0; t < 4; ++t)
            for (int bit : seed) word.push_back(bit ^ (t == 3));
        for (int changed = 0; changed <= 1; ++changed) {
            if (changed)
                for (int t = 0; t < 4; ++t)
                    for (int w = 0; w < 8; ++w) word[2560*t + 64*w] ^= 1;
            std::string name = changed ? "switched4048" : "word4048";
            name += k ? "-alt.hex" : ".hex";
            std::ifstream in(dir + "/" + name);
            std::string s, extra;
            if (!(in >> s) || (in >> extra)) throw std::runtime_error("cannot read " + name);
            Bits file = decode(s, 8192);
            if (file != word) throw std::runtime_error(name + " construction mismatch");
            if (changed) check(name, file, k ? 5790 : 5874, {});
            else check(name, file, k ? 6882 : 6840, direct_forms);
        }
    }
    return 0;
} catch (const std::exception &err) {
    std::cerr << err.what() << '\n';
    return 1;
}
