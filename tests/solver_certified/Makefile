# Copyright 2026 terpsichore-patch contributors
# Part of terpsichore-patch, a modified TERPSICHORE (2025 SPC-EPFL).
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.
# ----------------------------------------------------------------------

F90 ?= gfortran
FFLAGS ?= -fdefault-real-8 -O2 -g -fcheck=all -fbacktrace -ffpe-trap=invalid,zero,overflow
BUILD_DIR ?= .
DRIVER ?= $(BUILD_DIR)/test_solver_certified.x

.PHONY: all check test driver clean

all: test

check: test

test:
	./run_solver_certified_regressions.sh

driver: $(DRIVER)

$(DRIVER): test_solver_certified.f90 $(BUILD_DIR)/libterpsichore.a
	$(F90) $(FFLAGS) -I$(BUILD_DIR) -J$(BUILD_DIR) \
		-o $(DRIVER) test_solver_certified.f90 $(BUILD_DIR)/libterpsichore.a

clean:
	@if [ "$(BUILD_DIR)" != "." ]; then rm -f "$(DRIVER)"; fi
