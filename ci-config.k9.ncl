K9!
# SPDX-License-Identifier: MPL-2.0
# ci-config.k9.ncl — K9 contract for this repo's CI configuration
# (model: rsr-template-repo .machine_readable/self-validating/examples/ci-config.k9.ncl)

{
  pedigree = {
    schema_version = "1.0.0",
    component_type = "ci-configuration",
    security = {
      leash = 'Yard,
      trust_level = "validated-config",
      allow_network = false,
      allow_filesystem_write = false,
      allow_subprocess = false,
    },
    metadata = {
      name = "metamanifold-webui-ci-config",
      version = "1.0.0",
      description = "CI/CD configuration contract for MetaManifold-WebUI (estate fork)",
      author = "Jonathan D.A. Jewell <j.d.a.jewell@open.ac.uk>",
    },
  },

  ci = {
    platform
      | [| 'GitHubActions |]
      = 'GitHubActions,

    runners = ["ubuntu-24.04"],

    required_checks = [
      "CI",
      "Proven",
      "Estate Audit",
      "Security Policy",
      "Secret Scanner",
      "Language policy (no new Python)",
    ],

    policy = {
      no_python = true,
      no_node = true,
      signed_commits = true,
      fast_forward_only = true,
      sha_pinned_actions = true,
    },
  },
}
