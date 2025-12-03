# Makefile for HSC Simulation

# Compiler
CXX := g++

# Compiler flags
CXXFLAGS := -std=c++17 -Iinclude -Wall -O2

# Directories
SRCDIR := src
INCDIR := include
BUILDDIR := build
TARGET := hsc_simulation

# Source files
SOURCES := $(wildcard $(SRCDIR)/*.cpp)

# Object files
OBJECTS := $(patsubst $(SRCDIR)/%.cpp, $(BUILDDIR)/%.o, $(SOURCES))

# Executable
EXECUTABLE := $(TARGET)

.PHONY: all clean

all: $(EXECUTABLE)

$(EXECUTABLE): $(OBJECTS)
	$(CXX) $(CXXFLAGS) -o $@ $^

$(BUILDDIR)/%.o: $(SRCDIR)/%.cpp | $(BUILDDIR)
	$(CXX) $(CXXFLAGS) -c $< -o $@

$(BUILDDIR):
	mkdir -p $(BUILDDIR)

clean:
	rm -rf $(BUILDDIR) $(EXECUTABLE)
