#ifndef ARG_H
#define ARG_H

#include <argp.h>
#include <omp.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

struct arguments {
  char *input_file;
  char *output_file;
  char *query_file;
  int threads;
  int batch_mode;
  int light_mode;
};

static struct argp index_argp;
static struct argp query_argp;
static struct argp stats_argp;

static struct argp_option index_options[] = {
    {"input", 'i', "FILE", 0, "Input BCF file", 0},
    {"output", 'o', "FILE", 0, "Output SER file", 0},
    {"threads", 't', "N", 0, "Number of threads", 0},
    {0}};

static error_t index_parser(int key, char *arg, struct argp_state *state) {
  struct arguments *args = state->input;
  switch (key) {
  case 'i':
    args->input_file = arg;
    break;
  case 'o':
    args->output_file = arg;
    break;
  case 't':
    args->threads = atoi(arg);
    if (args->threads <= 0) {
      args->threads = 1;
      fprintf(stderr, "Negative number of threads, threads setted to 1\n");
    } else if (args->threads > omp_get_max_threads()) {
      args->threads = omp_get_max_threads();
      fprintf(stderr, "Max number of threads = %d, threads setted to %d\n",
              omp_get_max_threads(), args->threads);
    }
    break;
  case ARGP_KEY_END:
    if (!args->input_file || !args->output_file) {
      fprintf(stderr, "Missing required options\n\n");
      argp_help(&index_argp, stdout, ARGP_HELP_STD_HELP, state->argv[0]);
      exit(1);
    }
    break;

  default:
    return ARGP_ERR_UNKNOWN;
  }
  return 0;
}

static struct argp index_argp = {.options = index_options,
                                 .parser = index_parser,
                                 .args_doc = NULL,
                                 .doc = "index command",
                                 .children = NULL,
                                 .help_filter = NULL,
                                 .argp_domain = NULL};

static struct argp_option query_options[] = {
    {"input", 'i', "FILE", 0, "Input SER file", 0},
    {"query", 'q', "FILE", 0, "Query BCF file", 0},
    {"threads", 't', "N", 0, "Number of threads", 0},
    {"batch", 'b', 0, 0, "Query batch mode", 0},
    {"light", 'l', 0, 0, "Query light/multiplex mode (streaming)",
     0}, // Nuova opzione
    {0}};

static error_t query_parser(int key, char *arg, struct argp_state *state) {
  struct arguments *args = state->input;
  switch (key) {
  case 'i':
    args->input_file = arg;
    break;
  case 'q':
    args->query_file = arg;
    break;
  case 't':
    args->threads = atoi(arg);
    if (args->threads <= 0) {
      args->threads = 1;
      fprintf(stderr, "Negative number of threads, threads set to 1\n");
    } else if (args->threads > omp_get_max_threads()) {
      args->threads = omp_get_max_threads();
      fprintf(stderr, "Max number of threads = %d, threads set to %d\n",
              omp_get_max_threads(), args->threads);
    }
    break;
  case 'b':
    args->batch_mode = 1;
    break;
  case 'l':
    args->light_mode = 1;
    break;
  case ARGP_KEY_END:
    if (!args->input_file || !args->query_file) {
      fprintf(stderr, "Missing required options\n\n");
      argp_help(&query_argp, stdout, ARGP_HELP_STD_HELP, state->argv[0]);
      exit(1);
    }
    if (args->batch_mode && args->light_mode) {
      fprintf(
          stderr,
          "ERROR: Cannot use both --batch and --light mode simultaneously.\n");
      exit(1);
    }
    break;

  default:
    return ARGP_ERR_UNKNOWN;
  }
  return 0;
}

static struct argp query_argp = {.options = query_options,
                                 .parser = query_parser,
                                 .args_doc = NULL,
                                 .doc = "query command",
                                 .children = NULL,
                                 .help_filter = NULL,
                                 .argp_domain = NULL};

static struct argp_option stats_options[] = {
    {"input", 'i', "FILE", 0, "Input SER file", 0},
    {"threads", 't', "N", 0, "Number of threads", 0},
    {0}};

static error_t stats_parser(int key, char *arg, struct argp_state *state) {
  struct arguments *args = state->input;
  switch (key) {
  case 'i':
    args->input_file = arg;
    break;
  case 't':
    args->threads = atoi(arg);
    if (args->threads <= 0) {
      args->threads = 1;
      fprintf(stderr, "Negative number of threads, threads setted to 1\n");
    } else if (args->threads > omp_get_max_threads()) {
      args->threads = omp_get_max_threads();
      fprintf(stderr, "Max number of threads = %d, threads setted to %d\n",
              omp_get_max_threads(), args->threads);
    }
    break;

  case ARGP_KEY_END:
    if (!args->input_file) {
      fprintf(stderr, "Missing required options\n\n");
      argp_help(&stats_argp, stdout, ARGP_HELP_STD_HELP, state->argv[0]);
      exit(1);
    }
    break;

  default:
    return ARGP_ERR_UNKNOWN;
  }
  return 0;
}

static struct argp stats_argp = {.options = stats_options,
                                 .parser = stats_parser,
                                 .args_doc = NULL,
                                 .doc = "stats command",
                                 .children = NULL,
                                 .help_filter = NULL,
                                 .argp_domain = NULL};
#endif
