/**
 * sample_defs.cpp
 *
 * Purpose: Extends the samples of a CNF simplified by Arjun to the variables of the original CNF.
 *
 * This software may be modified and distributed under the terms of the MIT license.  See the
 * LICENSE file for details.
 */

#include "sample_defs.h"

#include <sysexits.h>

#include <cstdlib>
#include <fstream>
#include <sstream>

#include "rand_distributions.h"

void SampleDefs::Load(const std::string &file_name) {
  std::ifstream in(file_name);
  if (!in)
    ExitWithError("Cannot open file: " + file_name, EX_IOERR);
  std::string line, p, format;
  if (!std::getline(in, line) || !(std::istringstream(line) >> p >> format >> num_vars_
      >> num_simplified_vars_) || p != "p" || format != "defs" || num_vars_ == 0)
    ExitWithError("Invalid definitions file: " + file_name, EX_DATAERR);

  std::vector<bool> known(num_vars_ + 1, false);
  auto is_known = [&](long lit) {
    unsigned long id = std::labs(lit);
    return id != 0 && id < known.size() && known[id];
  };
  while (std::getline(in, line)) {
    std::istringstream ss(line);
    char type;
    Def def = {Type::FREE, 0, 0, 0};
    bool ok = static_cast<bool>(ss >> type >> def.target) && def.target > 0;
    if (ok) {
      switch (type) {
        case 'n':
          def.type = Type::SIMPLIFIED_LIT;
          ok = (ss >> def.a) && def.a != 0
               && static_cast<unsigned long>(std::labs(def.a)) <= num_simplified_vars_;
          break;
        case 'f':
          num_free_vars_++;
          break;
        case 'a':
          def.type = Type::AND;
          ok = (ss >> def.a >> def.b) && is_known(def.a) && is_known(def.b);
          break;
        case 'd':
          def.type = Type::EQUAL;
          ok = (ss >> def.a) && is_known(def.a);
          break;
        case 't':
          def.type = Type::TRUE_CONST;
          break;
        default:  // 'u': not determined by the sampling set
          ok = false;
      }
    }
    if (!ok)
      ExitWithError("Invalid line in the definitions file: " + line, EX_DATAERR);
    unsigned long target = def.target;
    bool is_var = target <= num_vars_;
    bool is_gate = type == 'a' || type == 't';
    // Gates are numbered in order
    if (is_var == is_gate || (is_var && known[target]) || (is_gate && target != known.size()))
      ExitWithError("Invalid line in the definitions file: " + line, EX_DATAERR);
    if (is_gate)
      known.push_back(true);
    else
      known[target] = true;
    defs_.push_back(def);
  }
  for (unsigned long var = 1; var <= num_vars_; var++)
    if (!known[var])
      ExitWithError("No definition for variable " + std::to_string(var), EX_DATAERR);
  max_id_ = known.size() - 1;
}

std::string SampleDefs::Extend(std::string sample) const {
  for (auto &val : sample)
    if (val == '*')
      val = Random::uniform(0, 1) ? '1' : '0';

  std::vector<char> vals(max_id_ + 1, 0);
  auto value = [&](long lit) { return lit > 0 ? vals[lit] : !vals[-lit]; };
  for (const auto &def : defs_) {
    char &val = vals[def.target];
    switch (def.type) {
      case Type::SIMPLIFIED_LIT: val = (sample[std::labs(def.a) - 1] == '1') == (def.a > 0); break;
      case Type::FREE: val = Random::uniform(0, 1); break;
      case Type::AND: val = value(def.a) && value(def.b); break;
      case Type::EQUAL: val = value(def.a); break;
      case Type::TRUE_CONST: val = 1; break;
    }
  }
  std::string extended(num_vars_, '0');
  for (unsigned long var = 1; var <= num_vars_; var++)
    if (vals[var])
      extended[var - 1] = '1';
  return extended;
}
