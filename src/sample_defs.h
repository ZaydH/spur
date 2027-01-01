/**
 * sample_defs.h
 *
 * Purpose: Extends the samples of a CNF simplified by Arjun to the variables of the original CNF.
 *
 * This software may be modified and distributed under the terms of the MIT license.  See the
 * LICENSE file for details.
 */

#ifndef SPUR_SAMPLE_DEFS_H
#define SPUR_SAMPLE_DEFS_H

#include <string>
#include <vector>

/**
 * The file written by "arjun --defs".
 */
class SampleDefs {
 public:
  void Load(const std::string &file_name);
  bool empty() const { return num_vars_ == 0; }
  unsigned long num_vars() const { return num_vars_; }
  unsigned long num_simplified_vars() const { return num_simplified_vars_; }
  /**
   * Number of original variables that can take any value and are not in the simplified CNF.
   */
  unsigned long num_free_vars() const { return num_free_vars_; }
  /**
   * @param sample Value of each variable of the simplified CNF: '0', '1' or '*'.
   * @return Value of each original variable: '0' or '1'. Each '*' and free variable gets a new
   * random value in each call.
   */
  std::string Extend(std::string sample) const;

 private:
  enum class Type { SIMPLIFIED_LIT, FREE, AND, EQUAL, TRUE_CONST };
  struct Def {
    Type type;
    long target;
    long a;
    long b;
  };
  std::vector<Def> defs_;
  unsigned long num_vars_ = 0;
  unsigned long num_simplified_vars_ = 0;
  unsigned long num_free_vars_ = 0;
  unsigned long max_id_ = 0;
};

#endif  // SPUR_SAMPLE_DEFS_H
