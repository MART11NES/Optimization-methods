#pragma once
#include "image.h"
#include <vector>
#include <cmath>
#include <algorithm>

inline Image gaussian_blur(const Image& img, double sigma) {
    if (sigma <= 1e-6) return img;
    int r = int(4.0 * sigma + 0.5);
    std::vector<double> kernel(size_t(2 * r + 1));
    double sum = 0.0;
    for (int t = -r; t <= r; ++t) {
        kernel[size_t(t + r)] = std::exp(-(double(t) * t) / (2.0 * sigma * sigma));
        sum += kernel[size_t(t + r)];
    }
    for (double& k : kernel) k /= sum;

    Image tmp(img.h, img.w), out(img.h, img.w);

    // Прохід 1: по горизонталі
    for (int i = 0; i < img.h; ++i) {
        for (int j = 0; j < img.w; ++j) {
            double acc = 0.0;
            for (int t = -r; t <= r; ++t) {
                int jj = std::min(std::max(j + t, 0), img.w - 1);
                acc += kernel[size_t(t + r)] * img.at(i, jj);
            }
            tmp.at(i, j) = acc;
        }
    }

    // Прохід 2: по вертикалі
    for (int i = 0; i < img.h; ++i) {
        for (int j = 0; j < img.w; ++j) {
            double acc = 0.0;
            for (int t = -r; t <= r; ++t) {
                int ii = std::min(std::max(i + t, 0), img.h - 1);
                acc += kernel[size_t(t + r)] * tmp.at(ii, j);
            }
            out.at(i, j) = acc;
        }
    }
    return out;
}

inline int mirror_idx(int index, int size) {
    if (index < 0) index = -index;
    if (index >= size) index = 2 * size - index - 2;
    return std::min(std::max(index, 0), size - 1);
}

inline Image bilateral_filter(const Image& img, double sigma_spatial, double sigma_range) {
    sigma_spatial = std::max(sigma_spatial, 1e-3);
    sigma_range = std::max(sigma_range, 1e-3);
    int r = int(std::min(std::max(long(std::nearbyint(2.0 * sigma_spatial)), 1L), 5L));
    Image out(img.h, img.w);
    double two_ss = 2.0 * sigma_spatial * sigma_spatial;
    double two_sr = 2.0 * sigma_range * sigma_range;

    for (int i = 0; i < img.h; ++i) {
        for (int j = 0; j < img.w; ++j) {
            double center = img.at(i, j);
            double num = 0.0, den = 0.0;
            for (int dy = -r; dy <= r; ++dy) {
                for (int dx = -r; dx <= r; ++dx) {
                    double neighbour = img.at(mirror_idx(i + dy, img.h), mirror_idx(j + dx, img.w));
                    double ws = std::exp(-(double(dx) * dx + double(dy) * dy) / two_ss);
                    double diff = neighbour - center;
                    double wr = std::exp(-(diff * diff) / two_sr);
                    double weight = ws * wr;
                    num += weight * neighbour;
                    den += weight;
                }
            }
            out.at(i, j) = num / den;
        }
    }
    return out;
}