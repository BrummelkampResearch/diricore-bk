/*-
 * SPDX-License-Identifier: BSD-2-Clause
 *
 * Copyright (c) 2024 NKI/AVL, Netherlands Cancer Institute
 *
 * Redistribution and use in source and binary forms, with or without
 * modification, are permitted provided that the following conditions are met:
 *
 * 1. Redistributions of source code must retain the above copyright notice, this
 *    list of conditions and the following disclaimer
 * 2. Redistributions in binary form must reproduce the above copyright notice,
 *    this list of conditions and the following disclaimer in the documentation
 *    and/or other materials provided with the distribution.
 *
 * THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND
 * ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED
 * WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
 * DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT OWNER OR CONTRIBUTORS BE LIABLE FOR
 * ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES
 * (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES;
 * LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND
 * ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
 * (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
 * SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
 */

// Code inspired by
// https://wikineo.github.io/2020/07/16/copy-load-redirect-and-tee-using-cpp-streambufs.html

#pragma once

#include <iostream>

template <typename char_type,
	typename traits = std::char_traits<char_type>>
class basic_teebuf : public std::basic_streambuf<char_type, traits>
{
  public:
	using int_type = traits::int_type;

	basic_teebuf(std::basic_streambuf<char_type, traits> *sb1,
		std::basic_streambuf<char_type, traits> *sb2)
		: sb1(sb1)
		, sb2(sb2)
	{
	}

  private:
	int sync() override
	{
		int const r1 = sb1->pubsync();
		int const r2 = sb2->pubsync();
		return r1 == 0 && r2 == 0 ? 0 : -1;
	}

	int_type overflow(int_type c) override
	{
		int_type const eof = traits::eof();

		if (traits::eq_int_type(c, eof))
		{
			return traits::not_eof(c);
		}
		else
		{
			char_type const ch = traits::to_char_type(c);
			int_type const r1 = sb1->sputc(ch);
			int_type const r2 = sb2->sputc(ch);

			return traits::eq_int_type(r1, eof) ||
			               traits::eq_int_type(r2, eof)
			           ? eof
			           : c;
		}
	}

  private:
	std::basic_streambuf<char_type, traits> *sb1;
	std::basic_streambuf<char_type, traits> *sb2;
};

typedef basic_teebuf<char> teebuf;

// --------------------------------------------------------------------

class teestream : public std::ostream
{
  public:
	// Construct an ostream which tees output to the supplied
	// ostreams.
	teestream(std::ostream &o1, std::ostream &o2)
		: std::ostream(&tbuf)
		, tbuf(o1.rdbuf(), o2.rdbuf())
	{
	}

  private:
	teebuf tbuf;
};
