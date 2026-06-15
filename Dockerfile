FROM ubuntu:24.04

# Avoid interactive prompts (e.g. tzdata) during apt installs.
ENV DEBIAN_FRONTEND=noninteractive

# Build- and run-time dependencies:
#   - build-essential, cmake, git, ca-certificates: compile the project and let
#     CMake's FetchContent clone + build SFML 3 from source.
#   - openmpi-bin, libopenmpi-dev: MPI runtime + headers (requirement:
#     "parallelized using MPI and the OpenMPI library").
#   - libeigen3-dev: Eigen, used for the grid matrices.
#   - the lib*-dev packages: dependencies required to build SFML 3 from source
#     (the same list documented in README.md).
RUN apt-get update && apt-get install -y --no-install-recommends \
    build-essential \
    cmake \
    git \
    ca-certificates \
    openmpi-bin \
    libopenmpi-dev \
    libeigen3-dev \
    libxrandr-dev \
    libxcursor-dev \
    libxi-dev \
    libudev-dev \
    libfreetype-dev \
    libflac-dev \
    libvorbis-dev \
    libgl1-mesa-dev \
    libegl1-mesa-dev \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /app

# Copy the project sources into the image.
COPY . /app

# Configure and build the game_of_life executable with CMake.
RUN cmake -S . -B build -DCMAKE_BUILD_TYPE=Release \
    && cmake --build build --parallel

# Default number of MPI processes. Overridden at run time with:
#   docker run -e GOL_NUM_MPI_PROCS=4 ...
ENV GOL_NUM_MPI_PROCS=1

# /scratch is the mount point used for input (-f) and output (output.txt) files.
# The container is started with:
#   docker run -v /path/to/local/folder:/scratch ...
VOLUME ["/scratch"]
WORKDIR /scratch

COPY docker-entrypoint.sh /usr/local/bin/docker-entrypoint.sh
RUN chmod +x /usr/local/bin/docker-entrypoint.sh

ENTRYPOINT ["/usr/local/bin/docker-entrypoint.sh"]
