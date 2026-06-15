//
// Created by work on 5/26/25.
//
//

#include "LocalGameOfLife.h"

#include "Logger.h"
#include <fstream>
#include <iostream>
#include <random>
#include <stdexcept>
#include <vector>

LocalGameOfLife::LocalGameOfLife(int local_rows, int local_cols,
                                 MPI_Comm cart_comm, int halo_size)
    : local_rows_(local_rows), local_cols_(local_cols), cart_comm_(cart_comm),
      halo_size_(halo_size) {
  /*
   * General initialization of the process local GameOfLife. Contains the
   * calculated neighbours / local sizes.
   */
  MPI_Comm_rank(cart_comm_, &cart_rank_);
  MPI_Comm_size(cart_comm_, &cart_size_);

  // Retrieve the topology information from the communicator. This was created
  // in the GameOfLife constructor and serves as main communicator for the
  // parallelization. See
  // https://www.mpich.org/static/docs/v3.1/www3/MPI_Cart_get.html
  int periods[2] = {0, 0};
  MPI_Cart_get(cart_comm_, 2, dims_, periods, coords_);

  // MPI_Cart_Shift is a nice helper functions to get the neighbours for the
  // topology. We use the periods of cartesian topology to implement the
  // toroidal/periodic boundary conditions of the Game Of Life. See
  // https://www.mpich.org/static/docs/v4.1/www3/MPI_Cart_shift.html

  // nbr_x_ are all neighbor ranks (==subgrids) in all 4 directions in 2D,
  // expressed via North, South, East, West.
  //
  // MPI_Cart_shift(comm, direction, disp, &rank_source, &rank_dest) returns the
  // rank that is 'disp' steps below (source) and above (dest) us along a given
  // dimension. Dimension 0 is the row direction (North/South), dimension 1 is
  // the column direction (West/East). Because the Cartesian communicator was
  // created with periodic boundaries, these wrap around at the global edges.
  // With a single process (mpirun -n 1) every neighbor is rank 0 itself, which
  // -- combined with exchange_halos() -- still yields the correct periodic
  // (toroidal) behavior, because the process exchanges its own edges with
  // itself.
  MPI_Cart_shift(cart_comm_, 0, 1, &nbr_n_, &nbr_s_);
  MPI_Cart_shift(cart_comm_, 1, 1, &nbr_w_, &nbr_e_);

  // Setup of current and next grid for Game Of Life. Check any web tutorial or
  // the wikipedia page for why two grids are used. The grid is enlarged by the
  // halo region on all four sides (halo_size_ cells per side), so the actual
  // owned cells live in the interior block
  // [halo_size_, halo_size_ + local_rows_) x [halo_size_, halo_size_ +
  // local_cols_) and the surrounding halo holds copies of the neighbors' edge
  // cells after exchange_halos().
  current_grid_ = Eigen::MatrixXi::Zero(local_rows_ + 2 * halo_size_,
                                        local_cols_ + 2 * halo_size_);
  next_grid_ = Eigen::MatrixXi::Zero(local_rows_ + 2 * halo_size_,
                                     local_cols_ + 2 * halo_size_);
}

void LocalGameOfLife::randomize(double alive_prob) {
  std::random_device rd;
  // Initialization of random number generator using the rank (cart_rank_) of
  // the process. This makes sure all processes are initialized with different
  // random numbers, otherwise the grid might look quite symmetric. Test it out
  // if you want!
  std::mt19937 gen(rd() + cart_rank_);
  std::bernoulli_distribution dist(alive_prob);
  for (int r = halo_size_; r < local_rows_ + halo_size_; ++r) {
    for (int c = halo_size_; c < local_cols_ + halo_size_; ++c) {
      current_grid_(r, c) = dist(gen) ? 1 : 0;
    }
  }
}

int LocalGameOfLife::count_alive_neighbors(int r, int c) const {
  /*
   * Method to count current alive neighbours based on the current grid and
   * returning the count. (r, c) is an interior cell index (already offset by
   * halo_size_). Because exchange_halos() has filled the halo region with the
   * neighboring processes' edge cells, we can index the 8 surrounding cells
   * directly -- no modulo wrap-around is needed anymore. The periodicity of the
   * Game Of Life is now provided by MPI (toroidal Cartesian topology + halo
   * exchange) instead of the modulo arithmetic used in the sequential case.
   */
  int count = 0;
  for (int dr = -1; dr <= 1; ++dr) {
    for (int dc = -1; dc <= 1; ++dc) {
      if (dr == 0 && dc == 0)
        continue;
      if (current_grid_(r + dr, c + dc) != 0)
        ++count;
    }
  }
  return count;
}

void LocalGameOfLife::exchange_halos() {
  MPI_Status status;

  DEBUG_LOG("Rank " << cart_rank_ << " neighbors: N=" << nbr_n_
                    << ", S=" << nbr_s_ << ", W=" << nbr_w_ << ", E=" << nbr_e_
                    << std::endl);

  // Halo exchange using blocking point-to-point communication (MPI_Sendrecv).
  // Only the four cardinal neighbors (N/S/W/E) are contacted -- no broadcast
  // and no communication to unrelated processes.
  //
  // The exchange is done in two phases. The order matters: by doing the
  // horizontal (West/East) exchange first and then sending FULL-WIDTH rows in
  // the vertical (North/South) phase, the diagonal-corner cells are filled
  // automatically via two cardinal hops. This is exactly why a halo of width 2
  // lets us avoid any explicit diagonal-neighbor communication.
  //
  // Eigen matrices are column-major, so neither a full row nor an arbitrary
  // sub-block is contiguous in memory. We therefore pack the cells to send into
  // contiguous std::vector buffers and unpack the received cells afterwards.
  const int h = halo_size_;
  const int total_cols = local_cols_ + 2 * h; // == current_grid_.cols()

  // ---------- Phase 1: West <-> East (exchange h columns) ----------
  // Buffers hold h columns of height local_rows_ (interior rows only).
  const int col_count = local_rows_ * h;
  std::vector<int> send_left(col_count), recv_left(col_count);
  std::vector<int> send_right(col_count), recv_right(col_count);

  for (int j = 0; j < h; ++j) {
    for (int i = 0; i < local_rows_; ++i) {
      // Leftmost interior columns [h, 2h) -> sent to the West neighbor.
      send_left[j * local_rows_ + i] = current_grid_(h + i, h + j);
      // Rightmost interior columns [local_cols_, local_cols_ + h) -> East.
      send_right[j * local_rows_ + i] = current_grid_(h + i, local_cols_ + j);
    }
  }

  // Send our left columns to West, receive East neighbor's left columns into
  // our right halo.
  MPI_Sendrecv(send_left.data(), col_count, MPI_INT, nbr_w_, 0,
               recv_right.data(), col_count, MPI_INT, nbr_e_, 0, cart_comm_,
               &status);
  // Send our right columns to East, receive West neighbor's right columns into
  // our left halo.
  MPI_Sendrecv(send_right.data(), col_count, MPI_INT, nbr_e_, 1,
               recv_left.data(), col_count, MPI_INT, nbr_w_, 1, cart_comm_,
               &status);

  for (int j = 0; j < h; ++j) {
    for (int i = 0; i < local_rows_; ++i) {
      // Right halo columns [local_cols_ + h, local_cols_ + 2h).
      current_grid_(h + i, local_cols_ + h + j) =
          recv_right[j * local_rows_ + i];
      // Left halo columns [0, h).
      current_grid_(h + i, j) = recv_left[j * local_rows_ + i];
    }
  }

  // ---------- Phase 2: North <-> South (exchange h full-width rows) ----------
  // Rows span the full width (including the left/right halo just filled in
  // phase 1), so the diagonal corners are carried along for free.
  const int row_count = h * total_cols;
  std::vector<int> send_top(row_count), recv_top(row_count);
  std::vector<int> send_bottom(row_count), recv_bottom(row_count);

  for (int i = 0; i < h; ++i) {
    for (int j = 0; j < total_cols; ++j) {
      // Top interior rows [h, 2h) -> sent to the North neighbor.
      send_top[i * total_cols + j] = current_grid_(h + i, j);
      // Bottom interior rows [local_rows_, local_rows_ + h) -> South.
      send_bottom[i * total_cols + j] = current_grid_(local_rows_ + i, j);
    }
  }

  // Send our top rows to North, receive South neighbor's top rows into our
  // bottom halo.
  MPI_Sendrecv(send_top.data(), row_count, MPI_INT, nbr_n_, 2,
               recv_bottom.data(), row_count, MPI_INT, nbr_s_, 2, cart_comm_,
               &status);
  // Send our bottom rows to South, receive North neighbor's bottom rows into
  // our top halo.
  MPI_Sendrecv(send_bottom.data(), row_count, MPI_INT, nbr_s_, 3,
               recv_top.data(), row_count, MPI_INT, nbr_n_, 3, cart_comm_,
               &status);

  for (int i = 0; i < h; ++i) {
    for (int j = 0; j < total_cols; ++j) {
      // Bottom halo rows [local_rows_ + h, local_rows_ + 2h).
      current_grid_(local_rows_ + h + i, j) = recv_bottom[i * total_cols + j];
      // Top halo rows [0, h).
      current_grid_(i, j) = recv_top[i * total_cols + j];
    }
  }
}

void LocalGameOfLife::print_matrix(const Eigen::MatrixXi &matrix) {
  // Little helper function, sometimes useful for printing small matrices.
  std::cout << matrix << std::endl << std::endl;
}

void LocalGameOfLife::step() {
  /*
   * This method implements an actual step of the simulation. It calls
   * exchange_halos() first because it must update the boundary region between
   * the processes!
   */
  exchange_halos();
  for (int r = halo_size_; r < local_rows_ + halo_size_; ++r) {
    for (int c = halo_size_; c < local_cols_ + halo_size_; ++c) {
      int neighbors = count_alive_neighbors(r, c);
      if (current_grid_(r, c) != 0) {
        next_grid_(r, c) = (neighbors == 2 || neighbors == 3) ? 1 : 0;
      } else {
        next_grid_(r, c) = (neighbors == 3) ? 1 : 0;
      }
    }
  }
  current_grid_.swap(next_grid_);
  ++local_iteration_;
}

void LocalGameOfLife::set_local_block(const Eigen::MatrixXi &block) {
  /*
   * You may ignore this method. It is required to distribute the input file (-f
   * option) to all ranks.
   */
  if (block.rows() != local_rows_ || block.cols() != local_cols_)
    throw std::runtime_error("set_local_block: size mismatch");

  current_grid_.setZero();
  current_grid_.block(halo_size_, halo_size_, local_rows_, local_cols_) = block;
}

int LocalGameOfLife::local_rows() const { return local_rows_; }

int LocalGameOfLife::local_cols() const { return local_cols_; }

Eigen::MatrixXi LocalGameOfLife::get_current_grid() { return current_grid_; }

MPI_Comm LocalGameOfLife::get_cart_comm() { return cart_comm_; }

void LocalGameOfLife::output_to_file(const std::string &identifier) const {
  /*
   * This is a debugging function that might be useful to investigate how the
   * local grid is looking at different steps and processes. It may help when
   * debugging issues with the exchange_halo() method!
   */
  auto filename = std::to_string(local_iteration_) + "_grid_proc_" +
                  identifier + std::to_string(cart_rank_) + ".txt";
  std::ofstream outfile(filename);
  if (!outfile) {
    throw std::runtime_error("Cannot open file: " + filename);
  }
  // Debug output will print full matrix including the halo on all edges
  // (2*halo_size)
  for (int r = 0; r < local_rows_ + 2 * halo_size_; ++r) {
    for (int c = 0; c < local_cols_ + 2 * halo_size_; ++c) {
      outfile << (current_grid_(r, c) == 1 ? '1' : '0');
    }
    outfile << '\n';
  }
}
