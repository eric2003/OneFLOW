#include "GeometryHash.h"

#include <array>
#include <cstdint>
#include <iomanip>
#include <sstream>
#include <vector>

namespace ONEFLOW {

std::string ComputeSha256(const std::string& input)
{
    static constexpr std::array<std::uint32_t, 64> constants{
        0x428a2f98,0x71374491,0xb5c0fbcf,0xe9b5dba5,0x3956c25b,0x59f111f1,0x923f82a4,0xab1c5ed5,
        0xd807aa98,0x12835b01,0x243185be,0x550c7dc3,0x72be5d74,0x80deb1fe,0x9bdc06a7,0xc19bf174,
        0xe49b69c1,0xefbe4786,0x0fc19dc6,0x240ca1cc,0x2de92c6f,0x4a7484aa,0x5cb0a9dc,0x76f988da,
        0x983e5152,0xa831c66d,0xb00327c8,0xbf597fc7,0xc6e00bf3,0xd5a79147,0x06ca6351,0x14292967,
        0x27b70a85,0x2e1b2138,0x4d2c6dfc,0x53380d13,0x650a7354,0x766a0abb,0x81c2c92e,0x92722c85,
        0xa2bfe8a1,0xa81a664b,0xc24b8b70,0xc76c51a3,0xd192e819,0xd6990624,0xf40e3585,0x106aa070,
        0x19a4c116,0x1e376c08,0x2748774c,0x34b0bcb5,0x391c0cb3,0x4ed8aa4a,0x5b9cca4f,0x682e6ff3,
        0x748f82ee,0x78a5636f,0x84c87814,0x8cc70208,0x90befffa,0xa4506ceb,0xbef9a3f7,0xc67178f2
    };
    const auto rotateRight = [](std::uint32_t value, int amount) {
        return (value >> amount) | (value << (32 - amount));
    };

    std::vector<unsigned char> data(input.begin(), input.end());
    const std::uint64_t bitLength =
        static_cast<std::uint64_t>(data.size()) * 8;
    data.push_back(0x80);
    while (data.size() % 64 != 56) data.push_back(0);
    for (int shift = 7; shift >= 0; --shift)
        data.push_back(static_cast<unsigned char>(bitLength >> (shift * 8)));

    std::array<std::uint32_t, 8> hash{
        0x6a09e667,0xbb67ae85,0x3c6ef372,0xa54ff53a,
        0x510e527f,0x9b05688c,0x1f83d9ab,0x5be0cd19
    };
    for (std::size_t offset = 0; offset < data.size(); offset += 64)
    {
        std::array<std::uint32_t, 64> words{};
        for (int i = 0; i < 16; ++i)
        {
            const std::size_t position = offset + 4 * static_cast<std::size_t>(i);
            words[static_cast<std::size_t>(i)] =
                (std::uint32_t(data[position]) << 24) |
                (std::uint32_t(data[position + 1]) << 16) |
                (std::uint32_t(data[position + 2]) << 8) |
                std::uint32_t(data[position + 3]);
        }
        for (int i = 16; i < 64; ++i)
        {
            const auto s0 = rotateRight(words[i - 15], 7) ^
                rotateRight(words[i - 15], 18) ^ (words[i - 15] >> 3);
            const auto s1 = rotateRight(words[i - 2], 17) ^
                rotateRight(words[i - 2], 19) ^ (words[i - 2] >> 10);
            words[i] = words[i - 16] + s0 + words[i - 7] + s1;
        }

        auto a = hash[0], b = hash[1], c = hash[2], d = hash[3];
        auto e = hash[4], f = hash[5], g = hash[6], h = hash[7];
        for (int i = 0; i < 64; ++i)
        {
            const auto sum1 = rotateRight(e, 6) ^ rotateRight(e, 11) ^
                rotateRight(e, 25);
            const auto choose = (e & f) ^ (~e & g);
            const auto temp1 = h + sum1 + choose + constants[i] + words[i];
            const auto sum0 = rotateRight(a, 2) ^ rotateRight(a, 13) ^
                rotateRight(a, 22);
            const auto majority = (a & b) ^ (a & c) ^ (b & c);
            const auto temp2 = sum0 + majority;
            h = g; g = f; f = e; e = d + temp1;
            d = c; c = b; b = a; a = temp1 + temp2;
        }
        hash[0] += a; hash[1] += b; hash[2] += c; hash[3] += d;
        hash[4] += e; hash[5] += f; hash[6] += g; hash[7] += h;
    }

    std::ostringstream output;
    output << std::hex << std::setfill('0');
    for (const auto value : hash) output << std::setw(8) << value;
    return output.str();
}

} // namespace ONEFLOW
