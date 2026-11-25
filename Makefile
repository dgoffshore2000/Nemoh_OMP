all: build

build:
	cmake -S. -Bbuild
	cmake --build build --parallel
