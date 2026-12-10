// ROOT entrypoint; implementation is split by working-point responsibility.
#include <src/cpp/working_point/Configuration.cxx>
#include <src/cpp/working_point/Input.cxx>
#include <src/cpp/working_point/Summary.cxx>
#include <src/cpp/working_point/MassFit.cxx>
#include <src/cpp/working_point/ScanQA.cxx>
#include <src/cpp/working_point/Workflow.cxx>

int ProcessWP(const char *config_path = "", const char *mix_mode_override = ""){
  try {
    return ProcessWPImpl(config_path, mix_mode_override);
  } catch(const std::exception &ex) {
    std::cerr << "[ProcessWP] Error: " << ex.what() << std::endl;
    return 1;
  }
}
