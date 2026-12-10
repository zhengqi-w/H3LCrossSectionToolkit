#include "h3l/core/Paths.h"
#include <string>

int main() {
    setenv("H3L_DATA_ROOT", "/tmp/h3l-data-one", 1);
    const char *first = H3LPaths::Path("${H3L_DATA_ROOT}/AO2D.root");
    if (std::string(first) != "/tmp/h3l-data-one/AO2D.root") return 1;
    setenv("H3L_DATA_ROOT", "/tmp/h3l-data-two", 1);
    if (H3LPaths::Expand("${H3L_DATA_ROOT}/AO2D.root") != "/tmp/h3l-data-two/AO2D.root") return 2;
    if (std::string(first) != "/tmp/h3l-data-one/AO2D.root") return 3;
    unsetenv("H3L_MISSING_INPUT_ROOT");
    bool rejected = false;
    try { H3LPaths::Expand("${H3L_MISSING_INPUT_ROOT}/AO2D.root"); }
    catch (const std::runtime_error &) { rejected = true; }
    if (!rejected) return 4;
    return 0;
}
