# Define the default output binary name. 
# You can override this when calling 'make'
OUT ?= bs_baseline

# Compiler and flags
CXX      = g++
CXXFLAGS = -std=c++11 -O3 -g

# Include directories and library paths/links
INCLUDES = -I../sdsl-lite/include
LDFLAGS  = -L../sdsl-lite/lib
LDLIBS   = -lsdsl

# Source files
SRC      = baseline_test.cpp

# Phony targets aren't actual files
.PHONY: all clean

# The default target
all: $(OUT)

# Rule to build the executable
$(OUT): $(SRC)
	$(CXX) $(CXXFLAGS) $(INCLUDES) $(LDFLAGS) $(SRC) $(LDLIBS) -o $(OUT)

# Clean up the generated binary
clean:
	rm -f $(OUT)