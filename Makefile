# Delegate to the project's CMake build without changing build.sh.
.PHONY: all configure check_environment
all: .build/CMakeCache.txt ; bash ./configure --build

.build/CMakeCache.txt: CMakeLists.txt ; bash ./configure
configure: ; bash ./configure
check_environment: ; python3 -B bin/check_environment
