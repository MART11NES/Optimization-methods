#pragma once
#include "rng.h"
#include <vector>
#include <cmath>
#include <algorithm>
#include <fstream>
#include <string>
#include <stdexcept>
#include <cstdio>
#include <cstdint> 

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

struct Image {
    int h = 0, w = 0;
    std::vector<double> px;

    Image() = default;
    Image(int h_, int w_, double v = 0.0) : h(h_), w(w_), px(size_t(h_) * w_, v) {}

    double&       at(int i, int j)       { return px[size_t(i) * w + j]; }
    const double& at(int i, int j) const { return px[size_t(i) * w + j]; }
};

inline Image clean_image(int size = 128) {
    Image img(size, size);
    for (int i = 0; i < size; ++i) {
        for (int j = 0; j < size; ++j) {
            double u = double(j) / (size - 1);
            double v = double(i) / (size - 1);

            // 1. Фон
            double val = 0.25 + 0.35 * (0.6 * u + 0.4 * v);
            val += 0.08 * std::cos(2.0 * M_PI *
                   std::sqrt((u - 0.5) * (u - 0.5) + (v - 0.5) * (v - 0.5)));

            // 2. Світле коло
            if ((u - 0.32) * (u - 0.32) + (v - 0.34) * (v - 0.34) <= 0.16 * 0.16)
                val = 0.92;

            // 3. Темний квадрат
            if (std::fabs(u - 0.70) <= 0.15 && std::fabs(v - 0.30) <= 0.15)
                val = 0.10;

            // 4. Трикутник
            if (v > 0.60 && v < 0.90 && std::fabs(u - 0.30) < 0.9 * (v - 0.60))
                val = 0.68;

            // 5. Шахівниця
            if (u > 0.58 && u < 0.92 && v > 0.60 && v < 0.90) {
                int cell = std::max(3, size / 12);
                val = (((j / cell) + (i / cell)) % 2 == 0) ? 0.85 : 0.20;
            }

            img.at(i, j) = std::min(std::max(val, 0.0), 1.0);
        }
    }

    // 6. Чотири білі смуги вгорі
    for (int idx = 0; idx < 4; ++idx) {
        int thickness = std::max(2, (4 - idx) * std::max(1, size / 64));
        int row = int(0.04 * size) + idx * std::max(3, size / 22);
        if (row + thickness < size) {
            for (int i = row; i < row + thickness; ++i)
                for (int j = int(0.05 * size); j < int(0.95 * size); ++j)
                    img.at(i, j) = 0.98;
        }
    }
    return img;
}

inline void write_pgm(const Image& img, const std::string& path) {
    std::ofstream out(path, std::ios::binary);
    if (!out) throw std::runtime_error("Не вдалося створити " + path);
    out << "P5\n" << img.w << " " << img.h << "\n255\n";
    for (double v : img.px) {
        double c = std::min(std::max(v, 0.0), 1.0);
        out.put(static_cast<char>(int(std::lround(c * 255.0))));
    }
}

inline void write_u32_be(std::ofstream& out, uint32_t v) {
    uint8_t buf[4] = {
        static_cast<uint8_t>((v >> 24) & 0xFF),
        static_cast<uint8_t>((v >> 16) & 0xFF),
        static_cast<uint8_t>((v >> 8) & 0xFF),
        static_cast<uint8_t>(v & 0xFF)
    };
    out.write(reinterpret_cast<const char*>(buf), 4);
}

inline void write_png_chunk(std::ofstream& out, const char type[4],
                            const std::vector<uint8_t>& data) {
    write_u32_be(out, static_cast<uint32_t>(data.size()));
    out.write(type, 4);
    if (!data.empty()) {
        out.write(reinterpret_cast<const char*>(data.data()),
                  static_cast<std::streamsize>(data.size()));
    }
    uint32_t crc = 0xFFFFFFFFu;
    auto update_crc = [&](uint8_t b) {
        crc ^= b;
        for (int k = 0; k < 8; ++k)
            crc = (crc & 1u) ? ((crc >> 1) ^ 0xEDB88320u) : (crc >> 1);
    };
    for (int i = 0; i < 4; ++i) update_crc(static_cast<uint8_t>(type[i]));
    for (uint8_t b : data) update_crc(b);
    write_u32_be(out, crc ^ 0xFFFFFFFFu);
}

inline void write_png(const Image& img, const std::string& path) {
    std::ofstream out(path, std::ios::binary);
    if (!out) throw std::runtime_error("Не вдалося створити " + path);

    const uint8_t sig[8] = {137, 80, 78, 71, 13, 10, 26, 10};
    out.write(reinterpret_cast<const char*>(sig), 8);

    // Заголовок IHDR (8-бітний grayscale)
    std::vector<uint8_t> ihdr(13, 0);
    uint32_t w = static_cast<uint32_t>(img.w);
    uint32_t h = static_cast<uint32_t>(img.h);
    ihdr[0] = (w >> 24) & 0xFF; ihdr[1] = (w >> 16) & 0xFF;
    ihdr[2] = (w >> 8)  & 0xFF; ihdr[3] = w & 0xFF;
    ihdr[4] = (h >> 24) & 0xFF; ihdr[5] = (h >> 16) & 0xFF;
    ihdr[6] = (h >> 8)  & 0xFF; ihdr[7] = h & 0xFF;
    ihdr[8] = 8; // глибина 8 біт
    ihdr[9] = 0; // відтінки сірого
    write_png_chunk(out, "IHDR", ihdr);

    // Пікселі з байтом фільтра 0 перед кожним рядком
    std::vector<uint8_t> raw;
    raw.reserve(size_t(img.h) * (size_t(img.w) + 1));
    for (int i = 0; i < img.h; ++i) {
        raw.push_back(0);
        for (int j = 0; j < img.w; ++j) {
            double c = std::min(std::max(img.at(i, j), 0.0), 1.0);
            raw.push_back(static_cast<uint8_t>(std::lround(c * 255.0)));
        }
    }

    // Потік zlib із нестиснутими блоками DEFLATE
    std::vector<uint8_t> zlib{0x78, 0x01};
    size_t pos = 0;
    do {
        size_t len = std::min<size_t>(65535, raw.size() - pos);
        uint16_t l16 = static_cast<uint16_t>(len);
        uint16_t nl16 = static_cast<uint16_t>(~l16);
        zlib.push_back((pos + len == raw.size()) ? 0x01 : 0x00);
        zlib.push_back(static_cast<uint8_t>(l16 & 0xFF));
        zlib.push_back(static_cast<uint8_t>((l16 >> 8) & 0xFF));
        zlib.push_back(static_cast<uint8_t>(nl16 & 0xFF));
        zlib.push_back(static_cast<uint8_t>((nl16 >> 8) & 0xFF));
        zlib.insert(zlib.end(), raw.begin() + static_cast<std::ptrdiff_t>(pos),
                    raw.begin() + static_cast<std::ptrdiff_t>(pos + len));
        pos += len;
    } while (pos < raw.size());

    uint32_t s1 = 1, s2 = 0;
    for (uint8_t b : raw) {
        s1 = (s1 + b) % 65521u;
        s2 = (s2 + s1) % 65521u;
    }
    uint32_t adler = (s2 << 16) | s1;
    zlib.push_back(static_cast<uint8_t>((adler >> 24) & 0xFF));
    zlib.push_back(static_cast<uint8_t>((adler >> 16) & 0xFF));
    zlib.push_back(static_cast<uint8_t>((adler >> 8)  & 0xFF));
    zlib.push_back(static_cast<uint8_t>(adler & 0xFF));

    write_png_chunk(out, "IDAT", zlib);
    write_png_chunk(out, "IEND", {});
}

inline Image read_pgm(const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    if (!in) throw std::runtime_error("Не вдалося відкрити " + path);
    std::string magic;
    int w, h, maxv;
    in >> magic >> w >> h >> maxv;
    if (magic != "P5") throw std::runtime_error("Це не файл P5 PGM");
    in.get();
    std::vector<unsigned char> buf(size_t(w) * h);
    in.read(reinterpret_cast<char*>(buf.data()), std::streamsize(buf.size()));
    Image img(h, w);
    for (size_t k = 0; k < buf.size(); ++k) img.px[k] = buf[k] / double(maxv);
    return img;
}

struct Noisy {
    Image raw;    // без обрізання — для лабораторної 5
    Image noisy;  // обрізане до [0, 1] — для лабораторних 1–4
};

inline Noisy add_noise(const Image& clean, double sigma, uint64_t seed) {
    Rng rng(seed);
    Image raw(clean.h, clean.w), noisy(clean.h, clean.w);
    for (int i = 0; i < clean.h; ++i) {
        for (int j = 0; j < clean.w; ++j) {
            double v = clean.at(i, j) + sigma * rng.normal();
            raw.at(i, j) = v;
            noisy.at(i, j) = std::min(std::max(v, 0.0), 1.0);
        }
    }
    return {raw, noisy};
}