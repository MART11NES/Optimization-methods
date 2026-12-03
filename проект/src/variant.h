#pragma once
#include <cstdint>

constexpr int      STUDENT_ID   = 5;
constexpr uint64_t SEED         = (uint64_t(STUDENT_ID) * 7919 + 104729) % 2147483647ULL; // 144324
constexpr double   NOISE_SIGMA  = 0.0774;   // сила шуму
constexpr double   X0           = 0.5043;   // початкова точка для лаб. 1
constexpr double   DELTA0       = 0.1091;   // початковий крок Свенна (лаб. 1)
constexpr double   EPS          = 1e-4;     // точність для лаб. 2
constexpr double   LAMBDA0      = 0.2642;   // початкове λ для лаб. 4
constexpr double   SIMPLEX_STEP = 0.6629;   // ребро симплекса Нелдера—Міда (лаб. 3)
constexpr int      IMG_SIZE     = 128;      // розмір зображення 128x128