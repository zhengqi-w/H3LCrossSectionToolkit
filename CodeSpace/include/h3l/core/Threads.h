#pragma once

#include "h3l/core/RootTypes.h"

namespace GeneralHelper {

inline void EnableImplicitMTWithPreferredThreads() {
  unsigned int preferred = std::thread::hardware_concurrency();
      if (preferred == 0) {
          preferred = 4;
      }
      const unsigned int nThreads = std::clamp(preferred, 2u, 12u);
      if (!ROOT::IsImplicitMTEnabled()) {
          ROOT::EnableImplicitMT(nThreads);
          std::cout << "[Info] Enabled ROOT implicit MT with " << nThreads << " threads\n";
  }
}

} // namespace GeneralHelper
